#!/usr/bin/env python3
"""Generate the tiny SYNTHETIC dataset used by `-profile test`.

Nothing here is real sequencing data. The point is a dataset small enough to run
in a couple of minutes on a laptop, with a KNOWN answer, so we can check that the
pipeline recovers it:

  * 300 fake genes, named with real MSigDB Hallmark gene symbols
  * 100 E2F-target genes are made HIGHER in tumor      (true log2FC about +1.5)
  * 100 oxidative-phosphorylation genes are made LOWER (true log2FC about -1.5)
  * 100 other genes are unchanged
  * 3 patients, each with a normal and a tumor sample (paired design)

Standard library only. Run from anywhere:   python tests/make_test_data.py
The output is deterministic (fixed seed), so re-running gives identical files.
"""
import contextlib
import gzip
import io
import itertools
import os
import random

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
GMT = os.path.join(ROOT, "data", "h.all.v2024.1.Hs.symbols.gmt")
OUT = os.path.join(HERE, "data")

SEED = 7
N_PAIRS = 12000          # read pairs per sample
READ_LEN = 50
FRAG_MEAN, FRAG_SD = 200, 20
N_UP, N_DOWN, N_BG = 100, 100, 100
EFFECT = 1.5             # average log2 fold change of the changed genes
PATIENTS = ["P1", "P2", "P3"]
CONDITIONS = ["normal", "tumor"]


def read_gmt(path):
    sets = {}
    with open(path) as fh:
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            sets[parts[0]] = parts[2:]
    return sets


def revcomp(seq):
    return seq.translate(str.maketrans("ACGT", "TGCA"))[::-1]


@contextlib.contextmanager
def gz_text(path):
    """Write a gzip text file with no timestamp, so output is reproducible."""
    raw = open(path, "wb")
    gz = gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0, compresslevel=9)
    text = io.TextIOWrapper(gz, encoding="ascii", newline="\n")
    try:
        yield text
    finally:
        text.close()
        raw.close()


def main():
    rng = random.Random(SEED)
    os.makedirs(OUT, exist_ok=True)

    # 1. Choose genes: real Hallmark symbols, three groups
    sets = read_gmt(GMT)
    e2f = sorted(set(sets["HALLMARK_E2F_TARGETS"]))
    oxphos = sorted(set(sets["HALLMARK_OXIDATIVE_PHOSPHORYLATION"]))
    up = rng.sample(e2f, N_UP)
    down = rng.sample([g for g in oxphos if g not in up], N_DOWN)
    other = sorted({g for name, genes in sets.items()
                    if name not in ("HALLMARK_E2F_TARGETS", "HALLMARK_OXIDATIVE_PHOSPHORYLATION")
                    for g in genes} - set(e2f) - set(oxphos))
    background = rng.sample(other, N_BG)

    genes = ([(g, "up") for g in up] + [(g, "down") for g in down]
             + [(g, "unchanged") for g in background])
    n = len(genes)

    # 2. Fake transcripts: one per gene, random sequence
    length = [rng.randint(800, 2000) for _ in range(n)]
    seq = ["".join(rng.choices("ACGT", k=length[i])) for i in range(n)]
    tid = ["TEST_T%04d" % (i + 1) for i in range(n)]
    gid = ["TEST_G%04d" % (i + 1) for i in range(n)]

    with gz_text(os.path.join(OUT, "transcripts.fa.gz")) as fh:
        for i in range(n):
            fh.write(">%s\n" % tid[i])
            for j in range(0, length[i], 60):
                fh.write(seq[i][j:j + 60] + "\n")

    with open(os.path.join(OUT, "tx2gene.tsv"), "w", newline="\n") as fh:
        for i in range(n):
            fh.write("%s\t%s\t%s\n" % (tid[i], gid[i], genes[i][0]))

    # 3. The "truth" for each gene: true log2 fold change (tumor vs normal)
    true_lfc = []
    for _, group in genes:
        sign = {"up": 1, "down": -1, "unchanged": 0}[group]
        true_lfc.append(sign * rng.gauss(EFFECT, 0.3) if sign else 0.0)
    with open(os.path.join(OUT, "truth.tsv"), "w", newline="\n") as fh:
        fh.write("gene_id\tsymbol\tgroup\ttrue_log2fc\n")
        for i in range(n):
            fh.write("%s\t%s\t%s\t%.3f\n" % (gid[i], genes[i][0], genes[i][1], true_lfc[i]))

    # 4. Expression model: baseline x patient effect x condition effect x small noise
    base = [rng.gauss(0, 1.0) for _ in range(n)]                       # log2 scale
    patient_effect = {p: [rng.gauss(0, 0.3) for _ in range(n)] for p in PATIENTS}

    rows = ["sample,patient,condition,fastq_1,fastq_2"]
    for p in PATIENTS:
        for cond in CONDITIONS:
            sample = "%s_%s" % (p, cond)
            log2expr = [base[i] + patient_effect[p][i] + rng.gauss(0, 0.15)
                        + (true_lfc[i] if cond == "tumor" else 0.0) for i in range(n)]
            weights = [2 ** log2expr[i] * length[i] for i in range(n)]   # fragments ~ abundance x length
            cum = list(itertools.accumulate(weights))
            picks = rng.choices(range(n), cum_weights=cum, k=N_PAIRS)

            r1_path = "data/%s_R1.fastq.gz" % sample
            r2_path = "data/%s_R2.fastq.gz" % sample
            qual = "I" * READ_LEN
            with gz_text(os.path.join(HERE, r1_path)) as f1, gz_text(os.path.join(HERE, r2_path)) as f2:
                for k, t in enumerate(picks, start=1):
                    flen = min(length[t], max(READ_LEN + 10, int(rng.gauss(FRAG_MEAN, FRAG_SD))))
                    start = rng.randint(0, length[t] - flen)
                    frag = seq[t][start:start + flen]
                    name = "@%s_%06d" % (sample, k)
                    f1.write("%s/1\n%s\n+\n%s\n" % (name, frag[:READ_LEN], qual))
                    f2.write("%s/2\n%s\n+\n%s\n" % (name, revcomp(frag[-READ_LEN:]), qual))
            rows.append("%s,%s,%s,%s,%s" % (sample, p, cond, r1_path, r2_path))

    # Paths in the sample sheet are relative to the sample sheet's own folder
    with open(os.path.join(HERE, "samplesheet_test.csv"), "w", newline="\n") as fh:
        fh.write("\n".join(rows) + "\n")

    print("Wrote test data to", OUT)
    print("genes: %d (up %d, down %d, unchanged %d) | samples: %d | pairs/sample: %d"
          % (n, N_UP, N_DOWN, N_BG, len(PATIENTS) * len(CONDITIONS), N_PAIRS))


if __name__ == "__main__":
    main()
