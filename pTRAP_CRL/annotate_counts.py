#!/usr/bin/env python3
"""
Join the ANN-ID -> gene-name table onto the featureCounts matrix and write a
clean annotated counts file.

Usage:
    python annotate_counts.py COUNTS.txt ann_gene_names.tsv OUTPUT.txt

Output: drops the featureCounts location columns (Chr/Start/End/Strand) but keeps
Length, and prepends gene_symbol / description / gene_label. gene_label is the
symbol when one exists, otherwise the original MAKER id (handy for plotting).
"""
import csv
import sys

DROP = {"Chr", "Start", "End", "Strand"}


def main(counts_path, lut_path, out_path):
    lut = {}
    with open(lut_path) as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            lut[row["id"]] = row

    with open(counts_path) as fh, open(out_path, "w") as out:
        reader = csv.reader((l for l in fh if not l.startswith("#")), delimiter="\t")
        header = next(reader)
        keep_idx = [i for i, c in enumerate(header) if c not in DROP]
        kept_header = [header[i] for i in keep_idx]
        # Geneid stays first; insert annotation columns right after it.
        out_header = [kept_header[0], "gene_symbol", "description", "gene_label"] + kept_header[1:]
        out.write("\t".join(out_header) + "\n")

        n = named = 0
        for row in reader:
            gid = row[0]
            info = lut.get(gid, {})
            symbol = info.get("gene_symbol", "")
            desc = info.get("description", "")
            label = symbol if symbol else gid
            kept = [row[i] for i in keep_idx]
            out.write("\t".join([kept[0], symbol, desc, label] + kept[1:]) + "\n")
            n += 1
            named += bool(symbol)

    sys.stderr.write(f"Wrote {n} genes to {out_path} ({named} with a symbol)\n")


if __name__ == "__main__":
    if len(sys.argv) != 4:
        sys.exit(__doc__)
    main(*sys.argv[1:])
