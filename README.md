# srCairn

A small-RNA read counting tool that builds its annotation from the reads themselves
instead of from a reference miRNA list, and assigns every read to exactly one locus.

Written for EBV miRNA quantification in NPC cell lines, but the method is not
virus-specific. Python 3, standard library only — no dependencies.

## Why

Counting small-RNA reads against a reference annotation (featureCounts + a miRBase
GTF) has two failure modes that this tool was built to expose and avoid:

1. **Reads that span two features are counted twice.** In a 58-cycle library, 9 of the
   19 EBV hairpins have both mature arms inside 58 nt. With `-O`, one read is credited
   to both arms and `Unassigned_Ambiguity` is reported as 0. Measured on C666: the
   summary counts 1,696,165 assigned reads while the per-feature table sums to
   1,715,464 — 19,299 extra credits (+1.14%), with nothing in either output
   reconciling them.
2. **Anything absent from the annotation is invisible.** Reads that map to the genome
   but to no annotated mature are reported only as `Unassigned_NoFeatures`
   (86,315 reads in C666) and never resolved.

Building the annotation from the aligned reads addresses both: every locus with reads
gets a feature, and each read belongs to one group.

## Install

```
git clone https://github.com/koridoesstuff/srcairn
python3 srcairn.py --help
```

## Use

```
# 1. dedupe each sample, merge, dedupe again
python3 srcairn.py collapse --out unique HK1=hk1.fasta C666=c666.fasta

# 2. group the unique sequences by genome position, write a GTF
python3 srcairn.py group --counts unique_counts.tsv --sam aligned.sam \
    --out groups --multi all

# 3. compare group counts against known counts (e.g. featureCounts)
python3 srcairn.py check --groups groups_counts.tsv --known known.tsv

# 4. mark groups that look like adapter, low complexity, multimapped, human or too long
python3 srcairn.py flag --groups groups_counts.tsv --out groups \
    --human human_aligned.fasta
```

`group` writes three files: `<out>.gtf` (one feature per group, named by seed
coordinates), `<out>_counts.tsv` (per-group counts per sample) and
`<out>_members.tsv` (every member sequence with its own coordinates, so counts can
be re-attributed read by read rather than by the seed alone).

### Options that change the counts

| option | effect |
|---|---|
| `group --multi all` | count a sequence at every position it aligns to (default: skip it) |
| `group --min-overlap` | a sequence joins a group if it overlaps the seed by this share of its own length (default 0.8) |
| `group --min-ratio` | a sequence joins only if its length is at least this share of the seed's length (default 0.5; 0 reproduces pre-v0.1 behaviour) |
| `check --any-strand` | count groups on both strands (default: the miRNA's strand only) |

## Validation

Benchmarked on GSM1308997 (HK1, EBV-negative) and GSM1308995 (C666, EBV-positive),
SRA PRJNA235331, aligned to EBV NC_007605.1 (171,823 bp).

- **Read-level attribution reproduces featureCounts exactly** on the 44 miRBase mature
  miRNAs: 1,715,464 = 1,715,464, 44/44 at +0.00%.
- **Seed-level attribution** is +0.003% (1,715,514) with 0/44 features off by more
  than 1%, after the `--min-ratio` fix. Before it: +0.153% with 4/44 off.
- **Independent external benchmark.** Chen et al. 2010 (PLoS ONE 5(9):e12745) reported
  four novel EBV miRNAs in these cell lines. The tool recovers three at exact 5'
  coordinates and exact sequence (BART12-5p, BART16-3p, BART22-5p). The fourth
  (BART15-5p) is correctly absent: 21 sequences share its 5' start but every read
  there is 31–58 nt, so no mature-length product exists in C666.
- **Cross-method agreement.** At five loci in C666, IGV coverage, featureCounts and
  the tool agree to 0.0035%; residual differences are featureCounts counting any
  ≥1 nt overlap versus IGV counting depth at a single base.

## Known limitations

Stated plainly because they affect how results should be read.

- **The seed is the most abundant sequence in a group.** At a locus dominated by
  full-length reads, the seed becomes full-length and the group then resembles an
  artifact. This is why a seed-length filter is unsafe.
- **The four flags must never be used as hard filters.** Measured against the known 44:
  `low_complexity` removes BART12-3p entirely (4,843 of 4,845 reads); `human_hit`
  removes BART20-5p's most abundant isomiR; `long` removes all four BHRF1 miRNAs.
  Only `multimapped` is safe. The tool flags and reports; it does not cut.
- **`--min-overlap 0.8` is not an optimised value.** Across 0.5–1.0 the group count
  runs 7,320 to 12,765 while three independent metric families stay flat: known-44
  read and seed attribution, recovery of the Chen novel miRNAs, and 5' start agreement
  (43 of 43 reachable matures at every setting, see below). Treat it as a granularity
  setting and the flat response as a robustness result. The 5' metric and its decision
  rule were fixed in writing before being run, to avoid selecting a metric that
  flatters the default.

- **5' start agreement is saturated, so it cannot discriminate either.** Of the 44
  miRBase matures, 43 have at least one read beginning at the exact annotated 5' start;
  the grouping seeds a group at all 43. The 44th, ebv-miR-BHRF1-2-3p, is unreachable —
  no read anywhere in C666 begins at its 5' start, the locus holding only eight reads,
  six of them full-length 58-mers. Report this as 43 of 43 reachable, not 43 of 44.
- **A sequence-only human screen is unsafe without a virus-negative control.**
  BART20-5p's dominant isomiR has a genuine 19/19 match on human chr18, yet the
  EBV-negative sample has zero reads there — so the match is coincidental and the
  reads are viral.

## Status

v0.1.0, prototype. Developed in the laboratory of Dr. Perpetua Muganda,
North Carolina A&T State University.

## Galaxy

Tool wrappers for Galaxy are in `galaxy/` — four tools matching the four subcommands,
plus a shared macros file. The script is standard-library only, so the sole requirement
is Python 3. See `galaxy/README.md` for install notes and current status.
