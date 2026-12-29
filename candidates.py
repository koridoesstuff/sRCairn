# candidates.py -- find novel EBV miRNA candidates among the unannotated groups.
# usage: python candidates.py groups2_flagged.tsv groups2_members.tsv [min_reads]
#
# filters, in order:
#   1. drop groups overlapping any of the 44 known miRNAs
#   2. drop groups flagged adapter. human_hit and low_complexity are NOT cut:
#      measured on groups3, low_complexity alone destroys BART12-3p (4,843 of
#      4,844 C666 reads) and human_hit removes BART20-5p's dominant isomiR,
#      which has 0 reads in the EBV-negative control and so is viral. Both are
#      reported in the flags column instead. adapter costs 0 known-miRNA reads.
#   3. drop groups below min_reads in C666
#   4. keep only groups with the isomiR signature: several member sequences
#      sharing one 5-prime start, with ragged 3-prime ends
import sys
from collections import Counter

FLAGGED = sys.argv[1] if len(sys.argv) > 1 else "groups2_flagged.tsv"
MEMBERS = sys.argv[2] if len(sys.argv) > 2 else "groups2_members.tsv"
MIN_READS = int(sys.argv[3]) if len(sys.argv) > 3 else 50

MAX_LEN      = 30   # a mature miRNA is ~18-25 nt
MIN_SHARED   = 3    # member sequences sharing the same 5-prime start
MIN_LENGTHS  = 2    # distinct lengths among those (ragged 3-prime end)
BAD_FLAGS    = ("adapter",)   # only adapter is safe as a cut (see note below)

KNOWN = [
    ('BHRF1-1-5p', 41474, 41495),
    ('BHRF1-2-5p', 42853, 42874),
    ('BHRF1-2-3p', 42888, 42909),
    ('BHRF1-3-5p', 42968, 42989),
    ('BART3-5p', 139087, 139107),
    ('BART3-3p', 139124, 139145),
    ('BART4-5p', 139228, 139249),
    ('BART4-3p', 139266, 139288),
    ('BART1-5p', 139351, 139374),
    ('BART1-3p', 139387, 139408),
    ('BART15-3p', 139553, 139574),
    ('BART5-5p', 139675, 139698),
    ('BART5-3p', 139717, 139734),
    ('BART16-5p', 139795, 139818),
    ('BART17-5p', 139915, 139936),
    ('BART17-3p', 139953, 139975),
    ('BART6-5p', 140033, 140054),
    ('BART6-3p', 140072, 140093),
    ('BART21-5p', 145514, 145534),
    ('BART21-3p', 145548, 145569),
    ('BART18-5p', 145962, 145983),
    ('BART18-3p', 145998, 146019),
    ('BART7-5p', 146439, 146460),
    ('BART7-3p', 146475, 146496),
    ('BART8-5p', 146772, 146793),
    ('BART8-3p', 146807, 146829),
    ('BART9-5p', 146959, 146980),
    ('BART9-3p', 146997, 147019),
    ('BART22-3p', 147203, 147225),
    ('BART10-5p', 147321, 147342),
    ('BART10-3p', 147356, 147378),
    ('BART11-5p', 147537, 147560),
    ('BART11-3p', 147575, 147595),
    ('BART12-3p', 147936, 147957),
    ('BART19-5p', 148215, 148237),
    ('BART19-3p', 148254, 148274),
    ('BART20-5p', 148339, 148359),
    ('BART20-3p', 148374, 148395),
    ('BART13-5p', 148526, 148547),
    ('BART13-3p', 148563, 148585),
    ('BART14-5p', 148744, 148765),
    ('BART14-3p', 148778, 148799),
    ('BART2-5p', 152747, 152768),
    ('BART2-3p', 152783, 152806),
]

# ---------- read the flagged groups ----------
groups = []
with open(FLAGGED) as f:
    hdr = f.readline().rstrip("\n").split("\t")
    nflag = len(hdr) - 1          # the flag column is last
    for line in f:
        p = line.rstrip("\n").split("\t")
        if len(p) < 12:
            continue
        groups.append({
            "id": p[0], "strand": p[2],
            "start": int(p[3]), "end": int(p[4]),
            "s_start": int(p[5]), "s_end": int(p[6]),
            "seed": p[7], "n": int(p[8]),
            "hk1": int(p[9]), "c666": int(p[10]),
            "flag": p[nflag],
        })
print("groups read                       : %d" % len(groups))

# ---------- members, indexed by group ----------
mem = {}
with open(MEMBERS) as f:
    f.readline()
    for line in f:
        p = line.rstrip("\n").split("\t")
        if len(p) < 8:
            continue
        mem.setdefault(p[0], []).append((int(p[3]), int(p[4]), p[5], int(p[6]), int(p[7])))

def drop(seq, why, keep):
    before = len(seq)
    out = [g for g in seq if keep(g)]
    print("  %-38s -%d  (%d left)" % (why, before - len(out), len(out)))
    return out

print("\nfiltering:")

# 1. known miRNAs
PROBE = 25          # test only the 5-prime miRNA-sized window of the seed
def not_known(g):
    if g["strand"] == "+":
        a, b = g["s_start"], min(g["s_end"], g["s_start"] + PROBE - 1)
    else:
        a, b = max(g["s_start"], g["s_end"] - PROBE + 1), g["s_end"]
    for name, s, e in KNOWN:
        if g["strand"] == "+" and a <= e and b >= s:
            return False
    return True
cur = drop(groups, "overlaps a known miRNA", not_known)

# 2. flags
cur = drop(cur, "flagged adapter",
           lambda g: not any(b in g["flag"] for b in BAD_FLAGS))

# 3. abundance
cur = drop(cur, "fewer than %d C666 reads" % MIN_READS,
           lambda g: g["c666"] >= MIN_READS)

# 4. isomiR signature
def signature(g):
    ms = mem.get(g["id"], [])
    if len(ms) < MIN_SHARED:
        return None
    # 5-prime end is the start on +, the end on -
    five = Counter(m[0] if g["strand"] == "+" else m[1] for m in ms)
    pos, n_at = five.most_common(1)[0]
    at_pos = [m for m in ms
              if (m[0] if g["strand"] == "+" else m[1]) == pos]
    lengths = set(m[1] - m[0] + 1 for m in at_pos)
    reads = sum(m[4] for m in at_pos)
    if n_at >= MIN_SHARED and len(lengths) >= MIN_LENGTHS and min(lengths) <= MAX_LEN:
        return (pos, n_at, len(lengths), reads)
    return None

sig = [(g, signature(g)) for g in cur]
cur = [(g, s) for g, s in sig if s]
print("  %-38s -%d  (%d left)" % ("no isomiR signature",
                                  len(sig) - len(cur), len(cur)))

# drop duplicate seed sequences (one read reported at several places)
seen, uniq = set(), []
for g, s in cur:
    if g["seed"] in seen:
        continue
    seen.add(g["seed"])
    uniq.append((g, s))
if len(uniq) != len(cur):
    print("  %-38s -%d  (%d left)" % ("duplicate seed sequence",
                                      len(cur) - len(uniq), len(uniq)))
cur = uniq

cur.sort(key=lambda x: -x[0]["c666"])

print("\n%d candidate(s)\n" % len(cur))
if cur:
    print("%-30s %6s %8s %7s %5s %5s %6s %-10s %-26s %s" %
          ("group", "strand", "C666", "HK1", "seqs", "same5", "lens",
           "verdict", "flags", "seed sequence"))
    for g, (pos, n_at, nlen, reads) in cur:
        # an EBV miRNA cannot be more abundant in the EBV-negative line
        if g["hk1"] >= g["c666"]:
            note = "HK1>=C666"
        elif g["hk1"] * 10 >= g["c666"]:
            note = "weak"
        else:
            note = "EBV-only"
        print("%-30s %6s %8d %7d %5d %5d %6d %-10s %-26s %s" %
              (g["id"], g["strand"], g["c666"], g["hk1"], g["n"], n_at, nlen,
               note, g["flag"], g["seed"]))
    n_ebv = sum(1 for g, s in cur if g["hk1"] * 10 < g["c666"])
    print("\n  EBV-only (HK1 under 10%% of C666) : %d of %d" % (n_ebv, len(cur)))
    print("  the rest are present in the EBV-negative control and are")
    print("  unlikely to be EBV miRNAs, whatever their shape.")
    print("\nfasta for BLAST (EBV-only candidates first):")
    for g, s in sorted(cur, key=lambda x: (x[0]["hk1"] * 10 >= x[0]["c666"],
                                           -x[0]["c666"])):
        print(">%s" % g["id"])
        print(g["seed"])
else:
    print("nothing survives the filters.")
