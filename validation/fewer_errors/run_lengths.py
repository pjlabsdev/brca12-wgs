"""What the reads show of homopolymer runs, against the assembly truth. Research use only.

    run_lengths.py table  REF.fa BAMDIR TRUTHDIR SAMPLES.txt               the table SEEN of src/tract.rs
    run_lengths.py errors REF.fa BAMDIR TRUTHDIR SAMPLES.txt CMPDIR        errors by what the reads say

CMPDIR/SAMPLE/cmp/records.tsv: output of brca12-validate compare. Needs samtools on the PATH.
Kinds of reads as in src/tract.rs: A both flanks seen, B only the flank before the run (in read
direction), C only the flank behind it.
"""
import collections, math, re, subprocess, sys
from concurrent.futures import ProcessPoolExecutor

MODE, FASTA, BAMS, TRUTH, LIST = sys.argv[1:6]
GENES = {"chr17": (43044294, 43170327), "chr13": (32315076, 32400268)}
OFF = {"chr17": 43030000, "chr13": 32300000}
REF = {c: "".join(subprocess.run(["samtools", "faidx", FASTA, f"{c}:{o + 1}-{o + 160000}"], capture_output=True, text=True, check=True).stdout.split("\n")[1:]).upper() for c, o in OFF.items()}
RUNS = [(c, OFF[c] + m.start(), OFF[c] + m.end(), m[0][0]) for c, (a, b) in GENES.items() for m in re.finditer(r"A{8,}|T{8,}|C{8,}|G{8,}", REF[c]) if a <= OFF[c] + m.start() < b]
BIN = (8, 12, 16, 20, 24, 28, 99)


def ham(a, b):
    return sum(x != y for x, y in zip(a, b))


def look(q, rev, b, L, R):
    best = None
    for m in re.finditer(b + "{4,}", q):
        i, j = m.span()
        hl = ham(q[i - 10:i], L) if i >= 10 else 99 if i >= 3 else None
        hr = ham(q[j:j + 10], R) if j + 10 <= len(q) else 99 if len(q) - j >= 3 else None
        if hl is None or hr is None:
            continue
        if hl <= 1 and hr <= 1:
            return "A", j - i
        if (hl <= 1 or hr <= 1) and not best:
            best = ("B" if (hl <= 1) != rev else "C"), j - i
    return best


def true_lengths(t, truth):
    c, a, e, b = t
    G, o, out = REF[c], OFF[c], []
    for k in (0, 1):
        cur, seq = a - 100, ""
        for f in truth:
            p, r, al = int(f[1]) - 1, f[3], f[4]
            if f[0] != c or not a - 100 <= p < e + 40 or f[9].split("|")[k] == "0":
                continue
            if p < cur:
                r, al, p = r[cur - p:], al[cur - p:], cur
            seq += G[cur - o:p - o] + al
            cur = p + len(r)
        x = look(seq + G[cur - o:e + 100 - o], False, b, G[a - o - 10:a - o], G[e - o:e - o + 10])
        if not x or x[0] != "A":
            return None
        out.append(x[1])
    return tuple(sorted(out))


def sample(s):
    bed = [(x[0], int(x[1]), int(x[2])) for x in (l.split() for l in open(f"{TRUTH}/{s}.truth.bed"))]
    truth = [l.rstrip().split("\t") for l in open(f"{TRUTH}/{s}.truth.vcf") if l[0] != "#"]
    reads = collections.defaultdict(list)
    for l in subprocess.run(["samtools", "view", "-F", "0x704", "-q", "20", f"{BAMS}/{s}.bam"], capture_output=True, text=True, check=True).stdout.splitlines():
        f = l.split("\t", 10)
        reads[f[2]].append((int(f[3]) - 1, bool(int(f[1]) & 16), f[9], f[0]))
    out = []
    for t in RUNS:
        c, a, e, b = t
        if not any(x[0] == c and x[1] <= a - 10 and e + 10 <= x[2] for x in bed):
            continue
        th = true_lengths(t, truth)
        if not th:
            continue
        by = {}
        for p, rev, q, name in reads[c]:
            if a - 150 < p < e + 60:
                x = look(q, rev, b, REF[c][a - OFF[c] - 10:a - OFF[c]], REF[c][e - OFF[c]:e - OFF[c] + 10])
                if x:
                    by.setdefault(name, []).append(x)
        seen = collections.Counter()
        for v in by.values():
            v = [x for x in v if x[0] == min(v)[0]]
            if len(set(v)) == 1:
                seen[v[0]] += 1
        out.append((s, t, th, seen))
    return out


def table(obs):
    out = {}
    for k in "ABC":
        for i in range(6):
            v = collections.Counter()
            for _, _, th, seen in obs:
                if th[0] == th[1] and BIN[i] <= th[0] < BIN[i + 1]:
                    for (kk, n), c in seen.items():
                        if kk == k:
                            v[max(-7, min(8, n - th[0]))] += c
            out[k, i] = [(v[d] + 0.2) / (sum(v.values()) + 3.2) for d in range(-7, 9)]
    return out


def errors(obs, tab, cmpdir):
    """indel errors in runs of 10 bases and more, by the likelihood of the reads that show both flanks:
    the best pair of lengths against the pair of the truth, without any prior"""
    out = collections.Counter()
    err = {}
    for s in open(LIST).read().split():
        e = err.setdefault(s, collections.Counter())
        for l in open(f"{cmpdir}/{s}/cmp/records.tsv").read().splitlines()[1:]:
            f = l.split("\t")
            if f[6] != "yes" and f[8] == "1" and len(f[3]) != len(f[4].split(",")[0]):
                e[f[1], int(f[2])] += 1
    def p(n, true):
        return tab["A", max(0, min(5, (true - 8) // 4))][max(-7, min(8, n - true)) + 7] + 0.003
    for s, (c, a, e, _), th, seen in obs:
        n = sum(err[s][c, x] for x in range(a, e + 1)) if e - a >= 10 else 0
        if not n:
            continue
        both = {k[1]: v for k, v in seen.items() if k[0] == "A"}
        def ll(x, y):
            return sum(v * math.log(0.5 * p(k, x) + 0.5 * p(k, y)) for k, v in both.items())
        if not both:
            out["no read shows the length"] += n
            continue
        d = max(ll(x, y) for x in both for y in both) - ll(*th)
        out["reads refute the truth (more than 10000 : 1)" if d > math.log(1e4) else "reads prefer another length (10 to 10000 : 1)" if d > math.log(10) else "reads do not decide"] += n
    return out


if __name__ == "__main__":
    with ProcessPoolExecutor() as x:
        obs = [r for v in x.map(sample, open(LIST).read().split()) for r in v]
    tab = table(obs)
    if MODE == "table":
        for k in "ABC":
            for i in range(6):
                print(k, BIN[i], " ".join(f"{x:.5f}" for x in tab[k, i]), sep="\t")
    else:
        for d in sys.argv[6:]:
            for k, n in sorted(errors(obs, tab, d).items()):
                print(d.rstrip("/").split("/")[-1], k, n, sep="\t")
