"""Builds assets/brca12_run_lengths.tsv. Research use only.

    known_lengths.py RUNS.tsv SAMPLES.txt TRUTHDIR SEENDIR OUT.tsv [LEAVE_ONE_OUT_DIR]

RUNS.tsv: `brca12-wgs call --repeats` of any sample (the places of the runs). TRUTHDIR: S.truth.vcf and
S.truth.bed of ../fewer_errors/raw_truth.py. SEENDIR/S.txt: the lines "run ..." on stderr of
`BRCA12_DEBUG_POS=0 brca12-wgs call S.bam /dev/null`. With LEAVE_ONE_OUT_DIR one table per sample is
written there, made without that sample (for `BRCA12_RUN_FILE`).
"""
import collections, os, re, sys

RUNS, LIST, TRUTH, SEEN, OUT = sys.argv[1:6]
S = open(LIST).read().split()
T = [l.split("\t")[:4] for l in open(RUNS).read().splitlines()[1:]]
T = [(c, int(s) - 1, int(e), u) for c, s, e, u in T if len(u) == 1]
KINDS = ("Both", "Before", "After")


def lengths(s):
    """run -> its length on the two haplotypes, None where another change lies in the run"""
    var, bed, out = collections.defaultdict(list), collections.defaultdict(list), {}
    for l in open(f"{TRUTH}/{s}.truth.vcf"):
        if l[0] != "#":
            f = l.rstrip("\n").split("\t")
            var[f[0]].append((int(f[1]) - 1, f[3], f[4].split(","), re.split(r"[/|]", f[9].split(":")[0])))
    for l in open(f"{TRUTH}/{s}.truth.bed"):
        f = l.split()
        bed[f[0]].append((int(f[1]), int(f[2])))
    for c, a, e, u in T:
        if not any(x <= a - 5 and y >= e + 5 for x, y in bed[c]):
            continue
        haps = []
        for h in (0, 1):
            n, clear = e - a, True
            for p, ref, alts, gt in var[c]:
                if p + len(ref) < a or p >= e + 1 or len(gt) < 2 or gt[h] in "0.":
                    continue
                q, x = ref, alts[int(gt[h]) - 1]
                while len(q) > 1 and len(x) > 1 and q[0] == x[0]:
                    q, x, p = q[1:], x[1:], p + 1
                while len(q) > 1 and len(x) > 1 and q[-1] == x[-1]:
                    q, x = q[:-1], x[:-1]
                if len(q) == len(x):
                    clear &= not (p < e and p + len(q) > a)
                    continue
                if p + len(q) < a or p >= e or (p + 1 == e and len(q) == 1 and set(x[1:]) != {u}):
                    continue
                if set(q[1:] + x[1:]) != {u}:
                    clear = False
                else:
                    n += len(x) - len(q)
            haps.append(n if clear else None)
        out[c, a, e, u] = haps
    return out


def seen(s, truth):
    """run with one known length -> (kind, bases off that length, read pairs)"""
    out = {}
    for l in open(f"{SEEN}/{s}.txt"):
        m = re.match(r"run (\d+)-\d+ (.) slippage [\d.]+: \{(.*?)\} by", l)
        k = next((t for t in T if t[1] == int(m[1]) and t[3] == m[2]), None) if m else None
        t = truth.get(k)
        if t and t[0] is not None and t[0] == t[1]:
            out[k] = [(kind, max(-7, min(8, int(n) - t[0])), int(c)) for kind, n, c in re.findall(r"\((\w+), (\d+)\): (\d+)", m[3]) if kind != "Part"]
    return out


L = {s: lengths(s) for s in S}
R = {s: seen(s, L[s]) for s in S}


def write(path, skip=None):
    with open(path, "w", newline="\n") as o:
        o.write("# lengths of the homopolymer runs on assembled haplotypes: chrom start end base length:haplotypes; then for the genomes with one length, bases off the true length:read pairs of kind both, before and after (src/tract.rs)\n")
        for t in T:
            n = collections.Counter(x for s in S if s != skip for x in L[s].get(t, []) if x is not None)
            off = collections.Counter()
            for s in S:
                if s != skip:
                    for kind, d, c in R[s].get(t, []):
                        off[kind, d] += c
            if sum(n.values()) >= 20:
                print(*t, ",".join(f"{k}:{c}" for k, c in sorted(n.items())), ";".join(",".join(f"{d}:{off[k, d]}" for d in range(-7, 9) if off[k, d]) for k in KINDS), sep="\t", file=o)


write(OUT)
if len(sys.argv) > 6:
    os.makedirs(sys.argv[6], exist_ok=True)
    for s in S:
        write(f"{sys.argv[6]}/{s}.tsv", s)
