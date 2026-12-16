#!/usr/bin/env python3
"""Simulate the tiny dataset used by `-profile test` (writes to the given folder).

The BCF names chromosomes chr1, chr2...; the panel uses 1, 2... with rs-style SNP IDs, and
every seventh panel SNP has ref and alt swapped. The BCF also holds a panel sample, an indel,
a multiallelic site and a chrX site, all of which the pipeline must drop.

Needs bcftools and plink (1.9) on PATH:  python3 tests/make_test_data.py tests/data
"""
import random
import subprocess
import sys
from pathlib import Path

out = Path(sys.argv[1])
out.mkdir(parents=True, exist_ok=True)
rng = random.Random(7)

POPS = ["pop_A", "pop_B", "pop_C", "pop_D"]
N_PER_POP = 20
CHROMS = [1, 2, 10, 22]
SNPS_PER_CHROM = 500
# True ancestry of the query samples, in POPS order
QUERY = {
    "Q_A": (1, 0, 0, 0),
    "Q_C": (0, 0, 1, 0),
    "Q_half_A_half_B": (0.5, 0.5, 0, 0),
    "Q_quarter_A_rest_D": (0.25, 0, 0, 0.75),
}

panel = [(f"{p}_{i:02d}", k) for k, p in enumerate(POPS) for i in range(N_PER_POP)]
in_both = panel[0][0]


def genotype(freqs, q):
    """Two alleles, each drawn from a population picked by the ancestry fractions."""
    return sum(rng.random() < freqs[rng.choices(range(len(POPS)), q)[0]] for _ in range(2))


sites = []
for c in CHROMS:
    for pos in sorted(rng.sample(range(1000, 10_000_000), SNPS_PER_CHROM)):
        ref, alt = rng.sample("ACGT", 2)
        sites.append((c, pos, ref, alt, [rng.uniform(0.05, 0.95) for _ in POPS]))

GT = {0: "0/0", 1: "0/1", 2: "1/1"}
header = ["##fileformat=VCFv4.2", '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">']
fixed = "#CHROM POS ID REF ALT QUAL FILTER INFO FORMAT".split()


def row(chrom, pos, ref, alt, gts):
    return "\t".join([chrom, str(pos), ".", ref, alt, ".", "PASS", ".", "GT", *gts])


panel_rows, batch_rows = [], []
for i, (c, pos, ref, alt, f) in enumerate(sites):
    ref_gt = [GT[genotype(f, [k == j for j in range(len(POPS))])] for _, k in panel]
    if i % 7:
        panel_row = row(str(c), pos, ref, alt, ref_gt)
    else:
        panel_row = row(str(c), pos, alt, ref, [g.translate({48: "1", 49: "0"}) for g in ref_gt])
    panel_rows.append(panel_row.replace("\t.\t", f"\trs{i + 1}\t", 1))
    q_gt = [GT[genotype(f, q)] for q in QUERY.values()]
    if i % 20:  # 5% of panel SNPs are absent from the batch
        batch_rows.append(row(f"chr{c}", pos, ref, alt, q_gt + [ref_gt[0]]))
n = len(QUERY) + 1
batch_rows.append(row("chr22", 10_000_001, "A", "AT", ["0/1"] * n))
batch_rows.append(row("chr22", 10_000_002, "A", "C,G", ["1/2"] * n))
batch_rows.append(row("chrX", 5000, "A", "C", ["0/1"] * n))

contigs = [f"##contig=<ID=chr{c}>" for c in [*CHROMS, "X"]]
vcf = "\n".join([*header, *contigs, "\t".join(fixed + [*QUERY, in_both]), *batch_rows]) + "\n"
subprocess.run(["bcftools", "view", "--no-version", "-Ob", "-o", str(out / "batch.bcf")],
               input=vcf, text=True, check=True)

panel_vcf = out / "panel.vcf"
panel_vcf.write_text("\n".join([*header, "\t".join(fixed + [s for s, _ in panel]), *panel_rows]) + "\n")
subprocess.run(["plink", "--vcf", str(panel_vcf), "--double-id", "--keep-allele-order",
                "--make-bed", "--out", str(out / "panel")], check=True, stdout=subprocess.DEVNULL)
panel_vcf.unlink()
for ext in ("log", "nosex"):
    (out / f"panel.{ext}").unlink(missing_ok=True)
(out / "panel.pop").write_text("".join(f"{POPS[k]}\n" for _, k in panel))
