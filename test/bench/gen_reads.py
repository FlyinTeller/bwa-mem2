#!/usr/bin/env python3
"""Generate paired reads from an existing reference (for quick cluster tests).

  gen_reads.py ref.fa out_prefix --pairs N --seed S

Writes out_prefix_1.fq.gz and out_prefix_2.fq.gz. Run several instances with
different seeds in parallel and concatenate the gzip files.
"""
import argparse, gzip, os, random, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from gen_testdata import revcomp, rand_seq, sequencing_errors, qual


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("ref")
    ap.add_argument("prefix")
    ap.add_argument("--pairs", type=int, default=250000)
    ap.add_argument("--seed", type=int, default=1)
    a = ap.parse_args()
    rng = random.Random(a.seed)
    contigs, cur = [], []
    for line in open(a.ref):
        if line.startswith(">"):
            if cur:
                contigs.append("".join(cur))
            cur = []
        else:
            cur.append(line.strip())
    contigs.append("".join(cur))
    f1 = gzip.open(a.prefix + "_1.fq.gz", "wt", compresslevel=4)
    f2 = gzip.open(a.prefix + "_2.fq.gz", "wt", compresslevel=4)
    for n in range(a.pairs):
        if rng.random() < 0.02:
            s1, s2 = rand_seq(rng, 151), rand_seq(rng, 151)
        else:
            ctg = rng.choice(contigs)
            ins = max(161, int(rng.gauss(400, 50)))
            pos = rng.randint(0, len(ctg) - ins - 1)
            frag = ctg[pos:pos + ins]
            if rng.random() < 0.5:
                frag = revcomp(frag)
            s1 = sequencing_errors(rng, frag[:151], 0.01, 0.001)
            s2 = sequencing_errors(rng, revcomp(frag)[:151], 0.015, 0.001)
        name = "s%d_%d" % (a.seed, n)
        f1.write("@%s/1\n%s\n+\n%s\n" % (name, s1, qual(rng, len(s1))))
        f2.write("@%s/2\n%s\n+\n%s\n" % (name, s2, qual(rng, len(s2))))
    f1.close(); f2.close()


if __name__ == "__main__":
    main()
