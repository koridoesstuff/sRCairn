#!/usr/bin/env python3
"""srCairn: de novo small RNA locus annotation and counting from aligned reads.

three commands:

  collapse   remove duplicate reads in each sample fasta, merge the samples,
             and remove duplicates again. writes one fasta of unique
             sequences and a table of how many reads each sample has per sequence.

  group      read the alignments of the unique sequences (sam), group the
             sequences that sit on the same spot of the genome, name each group
             by its coordinates, and write a gtf plus a count table per group.

  check      compare the group counts with known counts (for example
             featureCounts) for a list of known mirnas.

  flag       mark the groups that are adapter, low complexity, multimapped,
             human or too long to be a mature mirna. counts are not changed.

use:
  python3 srcairn.py collapse --out unique HK1=hk1.fasta C666=c666.fasta
  python3 srcairn.py group --counts unique_counts.tsv --sam aligned.sam --out groups
  python3 srcairn.py check --groups groups_counts.tsv --known known.tsv
  python3 srcairn.py flag --groups groups_counts.tsv --out groups \\
      --human human_aligned.fasta

options that change the counts:
  group --multi all     count a sequence at every spot it aligns (default: skip it)
  check --any-strand    count groups on both strands (default: the mirna's strand only)
  with both, the counts follow what featureCounts did on these bams.
"""
import argparse
import sys
from collections import defaultdict

COMPLEMENT = str.maketrans("ACGTN", "TGCAN")


def revcomp(seq):
    """reverse complement of a dna sequence."""
    return seq.translate(COMPLEMENT)[::-1]


def read_fasta(path):
    """yield one sequence per record. handles wrapped lines."""
    seq = []
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if line.startswith(">"):
                if seq:
                    yield "".join(seq).upper()
                seq = []
            elif line:
                seq.append(line)
    if seq:
        yield "".join(seq).upper()


# ---------- collapse ----------

def cmd_collapse(args):
    samples = []
    for item in args.samples:
        name, _, path = item.partition("=")
        if not name or not path:
            sys.exit(f"bad sample '{item}', use NAME=file.fasta")
        samples.append((name, path))

    # step 1: per sample, count each distinct sequence
    per_sample = {}
    for name, path in samples:
        counts = defaultdict(int)
        n = 0
        for seq in read_fasta(path):
            counts[seq] += 1
            n += 1
        per_sample[name] = counts
        print(f"{name}: {n} reads, {len(counts)} unique sequences")

    # step 2: merge, a sequence seen in both samples becomes one entry
    merged = set()
    for counts in per_sample.values():
        merged.update(counts)
    print(f"merged: {len(merged)} unique sequences")

    # sort by total reads so the ids are stable and the biggest come first
    names = [n for n, _ in samples]
    order = sorted(merged, key=lambda s: (-sum(per_sample[n].get(s, 0) for n in names), s))

    with open(f"{args.out}.fasta", "w") as fa, open(f"{args.out}_counts.tsv", "w") as tsv:
        tsv.write("id\tsequence\tlength\t" + "\t".join(names) + "\n")
        for i, seq in enumerate(order, 1):
            sid = f"u{i}"
            fa.write(f">{sid}\n{seq}\n")
            row = [str(per_sample[n].get(seq, 0)) for n in names]
            tsv.write(f"{sid}\t{seq}\t{len(seq)}\t" + "\t".join(row) + "\n")
    print(f"wrote {args.out}.fasta and {args.out}_counts.tsv")


# ---------- group ----------

def cigar_ref_length(cigar):
    """number of genome bases an alignment covers (M, D, N, =, X)."""
    length, num = 0, ""
    for ch in cigar:
        if ch.isdigit():
            num += ch
        else:
            if ch in "MDN=X":
                length += int(num)
            num = ""
    return length


def read_positions(sam_path):
    """map each sequence (as in the fasta) to its genome positions.

    a read on the minus strand is stored reverse complemented in the sam,
    so it is turned back before it is used as a key.
    """
    pos = defaultdict(set)
    with open(sam_path) as fh:
        for line in fh:
            if line.startswith("@"):
                continue
            f = line.rstrip("\n").split("\t")
            flag = int(f[1])
            if flag & 4:  # unmapped
                continue
            strand = "-" if flag & 16 else "+"
            seq = f[9].upper()
            if strand == "-":
                seq = revcomp(seq)
            start = int(f[3])
            end = start + cigar_ref_length(f[5]) - 1
            pos[seq].add((f[2], strand, start, end))
    return pos


def overlap(a_start, a_end, b_start, b_end):
    return max(0, min(a_end, b_end) - max(a_start, b_start) + 1)


def cmd_group(args):
    # load the unique sequences and their counts
    with open(args.counts) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        samples = header[3:]
        rows = [line.rstrip("\n").split("\t") for line in fh if line.strip()]
    pos = read_positions(args.sam)

    unplaced, multi = 0, 0
    placed = []  # (total reads, seq, counts, place)
    for r in rows:
        seq, counts = r[1], [int(x) for x in r[3:]]
        places = pos.get(seq)
        if not places:
            unplaced += 1
            continue
        if len(places) > 1:
            multi += 1
            if args.multi == "skip":
                # a sequence that fits more than one spot is left out
                continue
        # with --multi all, the sequence is counted once at every spot it fits
        for place in sorted(places):
            placed.append((sum(counts), seq, counts, place))
    kept = "counted at every spot" if args.multi == "all" else "skipped"
    print(f"unique sequences: {len(rows)}, placed more than once ({kept}): {multi}, "
          f"not aligned: {unplaced}")

    # group: the most abundant sequence starts a group (the seed). every other
    # sequence joins the first group on the same strand whose seed it overlaps
    # by at least --min-overlap of its own length, otherwise it starts a new group.
    placed.sort(key=lambda x: (-x[0], x[1]))
    groups = []
    by_strand = defaultdict(list)  # (chrom, strand) -> list of group indexes
    for total, seq, counts, (chrom, strand, start, end) in placed:
        length = end - start + 1
        home = None
        for gi in by_strand[(chrom, strand)]:
            g = groups[gi]
            seed_len = g["seed_end"] - g["seed_start"] + 1
            # a sequence much shorter than the seed is a different species that
            # happens to sit inside it, not an isomiR of it
            if length < args.min_ratio * seed_len:
                continue
            if overlap(start, end, g["seed_start"], g["seed_end"]) >= args.min_overlap * length:
                home = gi
                break
        if home is None:
            groups.append({"chrom": chrom, "strand": strand,
                           "seed_start": start, "seed_end": end, "seed_seq": seq,
                           "start": start, "end": end,
                           "counts": [0] * len(samples), "n_seqs": 0,
                           "members": []})
            home = len(groups) - 1
            by_strand[(chrom, strand)].append(home)
        g = groups[home]
        g["start"] = min(g["start"], start)
        g["end"] = max(g["end"], end)
        g["counts"] = [a + b for a, b in zip(g["counts"], counts)]
        g["n_seqs"] += 1
        # keep each member's own coordinates so counts can be attributed
        # read by read later, not by the group's seed alone
        g["members"].append((seq, start, end, counts))

    groups.sort(key=lambda g: (g["chrom"], g["start"], g["strand"]))
    with open(f"{args.out}.gtf", "w") as gtf, open(f"{args.out}_counts.tsv", "w") as tsv:
        tsv.write("group\tchrom\tstrand\tstart\tend\tseed_start\tseed_end\tseed_seq\tn_seqs\t"
                  + "\t".join(samples) + "\n")
        for g in groups:
            # the group is named by its seed position, the most common read
            gid = f"{g['chrom']}:{g['seed_start']}-{g['seed_end']}:{g['strand']}"
            gtf.write(f"{g['chrom']}\tsrCairn\texon\t{g['seed_start']}\t{g['seed_end']}\t.\t"
                      f"{g['strand']}\t.\tgene_id \"{gid}\"; transcript_id \"{gid}\";\n")
            tsv.write(f"{gid}\t{g['chrom']}\t{g['strand']}\t{g['start']}\t{g['end']}\t"
                      f"{g['seed_start']}\t{g['seed_end']}\t{g['seed_seq']}\t{g['n_seqs']}\t"
                      + "\t".join(map(str, g["counts"])) + "\n")
    with open(f"{args.out}_members.tsv", "w") as mem:
        mem.write("group\tchrom\tstrand\tstart\tend\tseq\t" + "\t".join(samples) + "\n")
        for g in groups:
            gid = f"{g['chrom']}:{g['seed_start']}-{g['seed_end']}:{g['strand']}"
            for seq, start, end, counts in sorted(g["members"], key=lambda m: (m[1], m[2])):
                mem.write(f"{gid}\t{g['chrom']}\t{g['strand']}\t{start}\t{end}\t{seq}\t"
                          + "\t".join(map(str, counts)) + "\n")

    print(f"groups: {len(groups)}, wrote {args.out}.gtf, {args.out}_counts.tsv "
          f"and {args.out}_members.tsv")


# ---------- check ----------

def cmd_check(args):
    with open(args.groups) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        samples = header[9:]
        groups = [line.rstrip("\n").split("\t") for line in fh if line.strip()]
    with open(args.known) as fh:
        kh = fh.readline().rstrip("\n").split("\t")
        known = [dict(zip(kh, line.rstrip("\n").split("\t"))) for line in fh if line.strip()]

    print("mirna\tsample\tknown\ttool\tdifference\tgroups used")
    for k in known:
        ks, ke = int(k["start"]), int(k["end"])
        # a group belongs to the mirna if its seed overlaps the mirna. by default
        # only groups on the mirna's own strand count, --any-strand counts both
        hits = [g for g in groups
                if g[1] == k["chrom"]
                and (args.any_strand or g[2] == k["strand"])
                and overlap(int(g[5]), int(g[6]), ks, ke) > 0]
        for i, s in enumerate(samples):
            col = f"{s.lower()}_featurecounts"
            if col not in k:
                continue
            want = int(k[col])
            got = sum(int(g[9 + i]) for g in hits)
            diff = got - want
            pct = f" ({100 * diff / want:+.2f}%)" if want else ""
            print(f"{k['name']}\t{s}\t{want}\t{got}\t{diff:+d}{pct}\t{len(hits)}")



# ---------- flag ----------

# pieces of the illumina kits used for small rna libraries. a group whose seed
# shares at least MIN_ADAPTER bases with any of these is adapter, not rna.
ADAPTERS = {
    "truseq_r1": "ACACTCTTTCCCTACACGACGCTCTTCCGATCT",
    "truseq_r2": "GTGACTGGAGTTCAGACGTGTGCTCTTCCGATCT",
    "smallrna_3p": "TGGAATTCTCGGGTGCCAAGG",
    "smallrna_5p": "GTTCAGAGTTCTACAGTCCGACGATC",
}
MIN_ADAPTER = 12


def adapter_hit(seq):
    """name of the adapter this sequence came from, or none."""
    for name, adapter in ADAPTERS.items():
        for probe in (adapter, revcomp(adapter)):
            for i in range(len(probe) - MIN_ADAPTER + 1):
                if probe[i:i + MIN_ADAPTER] in seq:
                    return name
    return None


def low_complexity(seq, max_share=0.6, max_two_letter=0.9):
    """true if one base, or two bases together, take up most of the sequence.
    catches the poly-c and g-rich reads that come from human dna."""
    if not seq:
        return False
    share = sorted((seq.count(b) / len(seq) for b in "ACGT"), reverse=True)
    return share[0] >= max_share or share[0] + share[1] >= max_two_letter


def cmd_flag(args):
    # sequences that also align somewhere in the human genome. these are
    # reads that are not viral, so a group whose seed is in this set is
    # marked human_hit.
    human = set()
    if args.human:
        human = set(read_fasta(args.human))
        print(f"human-aligned sequences loaded: {len(human)}")

    with open(args.groups) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        rows = [line.rstrip("\n").split("\t") for line in fh if line.strip()]

    # a seed sequence that turns up in more than one group was placed at more
    # than one spot in the genome, so its reads are counted more than once
    seen = defaultdict(int)
    for r in rows:
        seen[r[7]] += 1

    counts = defaultdict(int)
    # reads, not just groups, so you can say what share of a sample is artifact
    samples = header[9:]
    reads = defaultdict(lambda: [0] * len(samples))
    out = open(f"{args.out}_flagged.tsv", "w")
    out.write("\t".join(header) + "\tflag\n")
    for r in rows:
        seed = r[7]
        span = int(r[6]) - int(r[5]) + 1
        flags = []
        hit = adapter_hit(seed)
        if hit:
            flags.append("adapter:" + hit)
        if low_complexity(seed):
            flags.append("low_complexity")
        if span > args.max_len:
            flags.append(f"long:{span}nt")
        if seen[seed] > 1:
            flags.append(f"multimapped:{seen[seed]}")
        if span < args.min_len:
            flags.append(f"short:{span}nt")
        if seed in human:
            flags.append("human_hit")
        flag = ";".join(flags) if flags else "ok"
        n = [int(x) for x in r[9:]]
        for f in flags:
            counts[f.split(":")[0]] += 1
            reads[f.split(":")[0]] = [a + b for a, b in zip(reads[f.split(":")[0]], n)]
        counts["ok" if not flags else "flagged"] += 1
        reads["ok" if not flags else "flagged"] = [
            a + b for a, b in zip(reads["ok" if not flags else "flagged"], n)]
        reads["total"] = [a + b for a, b in zip(reads["total"], n)]
        out.write("\t".join(r) + "\t" + flag + "\n")
    out.close()

    print(f"groups: {len(rows)}, clean: {counts['ok']}, flagged: {counts['flagged']}")
    for name in ("adapter", "low_complexity", "long", "multimapped", "short", "human_hit"):
        if counts[name]:
            print(f"  {name}: {counts[name]}")
    print("\nreads per flag (" + ", ".join(samples) + "):")
    total = reads["total"]
    for name in ("ok", "flagged", "adapter", "low_complexity", "long",
                 "multimapped", "short", "human_hit"):
        if name in reads:
            got = reads[name]
            share = ", ".join(f"{100 * a / b:.1f}%" if b else "-"
                              for a, b in zip(got, total))
            print(f"  {name:<15} " + ", ".join(f"{a:>9,}" for a in got) + f"   ({share})")
    print(f"  {'total':<15} " + ", ".join(f"{a:>9,}" for a in total))
    print(f"\nwrote {args.out}_flagged.tsv")


def main():
    p = argparse.ArgumentParser(description="srCairn: de novo small RNA locus annotation and counting from aligned reads")
    sub = p.add_subparsers(dest="cmd", required=True)

    c = sub.add_parser("collapse", help="dedupe each sample, merge, dedupe again")
    c.add_argument("--out", required=True, help="output prefix")
    c.add_argument("samples", nargs="+", help="NAME=file.fasta, one per sample")

    g = sub.add_parser("group", help="group sequences by genome position, write gtf")
    g.add_argument("--counts", required=True, help="the _counts.tsv from collapse")
    g.add_argument("--sam", required=True, help="alignments of the sequences (sam)")
    g.add_argument("--out", required=True, help="output prefix")
    g.add_argument("--min-overlap", type=float, default=0.8,
                   help="share of a read that must overlap a group seed to join it (default 0.8)")
    g.add_argument("--min-ratio", type=float, default=0.5,
                   help="a sequence joins a group only if its length is at least this "
                        "share of the seed's length (default 0.5; 0 is the old behaviour)")
    g.add_argument("--multi", choices=["skip", "all"], default="skip",
                   help="sequences placed at more than one spot: skip them (default) "
                        "or count them at every spot (what featureCounts did here)")

    k = sub.add_parser("check", help="compare group counts with known counts")
    k.add_argument("--groups", required=True, help="the _counts.tsv from group")
    k.add_argument("--known", required=True, help="table of known mirnas and counts")
    k.add_argument("--any-strand", action="store_true",
                   help="count groups on both strands, as featureCounts did here")

    f = sub.add_parser("flag", help="mark groups that are adapter, repeat or degradation")
    f.add_argument("--groups", required=True, help="the _counts.tsv from group")
    f.add_argument("--out", required=True, help="output prefix")
    f.add_argument("--max-len", type=int, default=30,
                   help="a group longer than this is degradation, not a mature mirna (default 30)")
    f.add_argument("--human", default=None,
                   help="fasta of the sequences that aligned to the human genome "
                        "(the 'aligned' output of sR_bowtie against hg38)")
    f.add_argument("--min-len", type=int, default=15,
                   help="a group shorter than this is too short to trust (default 15)")

    args = p.parse_args()
    {"collapse": cmd_collapse, "group": cmd_group, "check": cmd_check,
     "flag": cmd_flag}[args.cmd](args)


if __name__ == "__main__":
    main()
