#!/usr/bin/env python3
"""Turn an ADAMIXTURE .Q file into a CSV of the batch samples.

    label_results.py <run.K.Q> <merged.fam> <merged.pop> <out.csv>

adamixture-supervised numbers populations by first appearance in the .pop file, so that
is the order of the .Q columns. Batch samples are the rows labelled "-".
"""
import csv
import sys


def rows(path):
    with open(path) as f:
        return [line.split() for line in f if line.strip()]


def main(q_path, fam_path, pop_path, csv_path):
    q = rows(q_path)
    samples = [r[1] for r in rows(fam_path)]
    labels = [r[0] for r in rows(pop_path)]
    populations = list(dict.fromkeys(label for label in labels if label != "-"))

    if not len(q) == len(samples) == len(labels):
        sys.exit(f"ERROR: row counts differ: .Q {len(q)}, .fam {len(samples)}, .pop {len(labels)}")
    if any(len(r) != len(populations) for r in q):
        sys.exit(f"ERROR: .Q does not have one column for each of the {len(populations)} populations")

    with open(csv_path, "w", newline="") as f:
        out = csv.writer(f, lineterminator="\n")
        out.writerow(["sample", "top_population", "top_fraction", *populations])
        for sample, label, fractions in zip(samples, labels, q):
            if label == "-":
                top = max(range(len(populations)), key=lambda i: float(fractions[i]))
                out.writerow([sample, populations[top], fractions[top], *fractions])


if __name__ == "__main__":
    if len(sys.argv) != 5:
        sys.exit(__doc__)
    main(*sys.argv[1:])
