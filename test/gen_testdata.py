#!/usr/bin/env python3
"""Generate a small synthetic reference and read sets for regression tests.

Everything is derived from a fixed seed, so the files are reproducible.
The reference contains exact and near-exact repeats so that many reads have
several equally good hits (this exercises the tie-breaking that depends on
the global read index), and the reads have variable length, substitutions,
indels, a few N bases and a share of unmappable pairs.

Usage: gen_testdata.py OUTDIR [--genome-mb 5] [--pairs 400000] [--seed 1]

Writes into OUTDIR:
  ref.fa                reference (several contigs)
  r1.fq.gz, r2.fq.gz    paired reads, two files
  se.fq.gz              single-end reads (= r1)
  interleaved.fq.gz     interleaved pairs with unpaired reads mixed in (for -p)
"""
import argparse
import gzip
import os
import random

COMP = str.maketrans("ACGTN", "TGCAN")


def revcomp(s):
    return s.translate(COMP)[::-1]


def rand_seq(rng, n):
    return "".join(rng.choices("ACGT", k=n))


def mutate(rng, s, rate):
    out = []
    for c in s:
        if rng.random() < rate:
            out.append(rng.choice("ACGT"))
        else:
            out.append(c)
    return "".join(out)


def make_reference(rng, total):
    n_contigs = 6
    contigs = []
    for i in range(n_contigs):
        contigs.append(list(rand_seq(rng, total // n_contigs)))
    # plant repeats: copies of a few elements, exact and slightly diverged
    for _ in range(40):
        elem = rand_seq(rng, rng.randint(300, 3000))
        copies = rng.randint(2, 8)
        for c in range(copies):
            e = elem if c < 2 else mutate(rng, elem, rng.choice([0.0, 0.005, 0.02]))
            if rng.random() < 0.5:
                e = revcomp(e)
            ctg = rng.choice(contigs)
            pos = rng.randint(0, len(ctg) - len(e) - 1)
            ctg[pos:pos + len(e)] = e
    # a short N stretch
    contigs[1][5000:5100] = "N" * 100
    return ["".join(c) for c in contigs]


def sequencing_errors(rng, s, sub, indel):
    out = []
    i = 0
    while i < len(s):
        r = rng.random()
        if r < sub:
            out.append(rng.choice("ACGT"))
        elif r < sub + indel / 2:
            pass  # deletion
        elif r < sub + indel:
            out.append(s[i])
            out.append(rng.choice("ACGT"))  # insertion
        else:
            out.append(s[i])
        i += 1
    return "".join(out)


def qual(rng, n):
    return "".join(chr(33 + min(40, max(2, int(rng.gauss(34, 5))))) for _ in range(n))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("outdir")
    ap.add_argument("--genome-mb", type=float, default=5.0)
    ap.add_argument("--pairs", type=int, default=400000)
    ap.add_argument("--seed", type=int, default=1)
    a = ap.parse_args()
    rng = random.Random(a.seed)
    os.makedirs(a.outdir, exist_ok=True)

    contigs = make_reference(rng, int(a.genome_mb * 1e6))
    with open(os.path.join(a.outdir, "ref.fa"), "w") as f:
        for i, c in enumerate(contigs):
            f.write(">chr%d synthetic contig %d\n" % (i + 1, i + 1))
            for j in range(0, len(c), 80):
                f.write(c[j:j + 80] + "\n")

    f1 = gzip.open(os.path.join(a.outdir, "r1.fq.gz"), "wt", compresslevel=4)
    f2 = gzip.open(os.path.join(a.outdir, "r2.fq.gz"), "wt", compresslevel=4)
    fs = gzip.open(os.path.join(a.outdir, "se.fq.gz"), "wt", compresslevel=4)
    fi = gzip.open(os.path.join(a.outdir, "interleaved.fq.gz"), "wt", compresslevel=4)

    for n in range(a.pairs):
        # read lengths: mostly 151, some trimmed
        l1 = 151 if rng.random() < 0.7 else rng.randint(60, 151)
        l2 = 151 if rng.random() < 0.7 else rng.randint(60, 151)
        if rng.random() < 0.02:  # unmappable pair
            s1, s2 = rand_seq(rng, l1), rand_seq(rng, l2)
        else:
            ctg = rng.choice(contigs)
            ins = max(max(l1, l2) + 10, int(rng.gauss(400, 50)))
            pos = rng.randint(0, len(ctg) - ins - 1)
            frag = ctg[pos:pos + ins]
            if rng.random() < 0.5:
                frag = revcomp(frag)
            s1 = sequencing_errors(rng, frag[:l1], 0.01, 0.001)
            s2 = sequencing_errors(rng, revcomp(frag)[:l2], 0.015, 0.001)
        if rng.random() < 0.01:
            p = rng.randint(0, len(s1) - 1)
            s1 = s1[:p] + "N" + s1[p + 1:]
        q1, q2 = qual(rng, len(s1)), qual(rng, len(s2))
        name = "read%07d" % n
        comment = "BC:Z:%s" % rand_seq(rng, 8)
        f1.write("@%s/1 %s\n%s\n+\n%s\n" % (name, comment, s1, q1))
        f2.write("@%s/2 %s\n%s\n+\n%s\n" % (name, comment, s2, q2))
        fs.write("@%s %s\n%s\n+\n%s\n" % (name, comment, s1, q1))
        # interleaved file: 5% of the pairs lose one mate
        r = rng.random()
        if r >= 0.025:
            fi.write("@%s/1 %s\n%s\n+\n%s\n" % (name, comment, s1, q1))
        if r < 0.025 or r >= 0.05:
            fi.write("@%s/2 %s\n%s\n+\n%s\n" % (name, comment, s2, q2))
    for f in (f1, f2, fs, fi):
        f.close()


if __name__ == "__main__":
    main()
