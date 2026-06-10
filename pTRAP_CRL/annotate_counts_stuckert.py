#!/usr/bin/env python3
"""
Clean and annotate a featureCounts matrix from the Stuckert (NCBI Gnomon) genome.

- Drops Chr/Start/End/Strand columns, keeps Length.
- Shortens BAM-path column headers to sample names (e.g. B1-input).
- Adds a description column from the GFF (gene features).

Usage:
    python annotate_counts_stuckert.py COUNTS.txt GENOME.gff OUTPUT.txt
"""

import csv
import re
import sys
import urllib.parse

DROP = {"Chr", "Start", "End", "Strand"}

ID_RE = re.compile(r"(?:^|;)ID=([^;]+)")
GENE_RE = re.compile(r"(?:^|;)gene=([^;]+)")
DESC_RE = re.compile(r"(?:^|;)description=([^;]+)")


def parse_gff(gff_path):
    """Return dict: gene_symbol -> description from gene features."""
    lut = {}
    with open(gff_path) as fh:
        for line in fh:
            if line.startswith("#") or "\t" not in line:
                continue
            cols = line.rstrip("\n").split("\t")
            if len(cols) < 9 or cols[2] != "gene":
                continue
            attrs = cols[8]
            gm = GENE_RE.search(attrs)
            if not gm:
                continue
            gene = urllib.parse.unquote(gm.group(1)).strip()
            dm = DESC_RE.search(attrs)
            desc = urllib.parse.unquote(dm.group(1)).strip() if dm else ""
            lut[gene] = desc
    return lut


def short_name(col):
    """brain-B1-input_S1.sorted.bam (or full path) -> B1-input."""
    base = col.split("/")[-1]                  # drop path
    base = re.sub(r"\.sorted\.bam$", "", base) # drop extension
    base = re.sub(r"^brain-", "", base)        # drop prefix
    base = re.sub(r"_S\d+$", "", base)         # drop _S## lane tag
    return base


def main(counts_path, gff_path, out_path):
    lut = parse_gff(gff_path)
    sys.stderr.write(f"Loaded descriptions for {len(lut)} genes from GFF\n")

    with open(counts_path) as fh, open(out_path, "w") as out:
        reader = csv.reader(
            (l for l in fh if not l.startswith("#")), delimiter="\t"
        )
        header = next(reader)
        keep_idx = [i for i, c in enumerate(header) if c not in DROP]
        kept_header = [header[i] for i in keep_idx]

        # kept_header[0] = Geneid, kept_header[1] = Length, rest = BAM paths
        sample_cols = [short_name(c) for c in kept_header[2:]]
        out_header = [kept_header[0], "description", kept_header[1]] + sample_cols
        out.write("\t".join(out_header) + "\n")

        for row in reader:
            gene = row[0]
            desc = lut.get(gene, "")
            kept = [row[i] for i in keep_idx]
            out.write("\t".join([kept[0], desc, kept[1]] + kept[2:]) + "\n")

    sys.stderr.write(f"Done -> {out_path}\n")


if __name__ == "__main__":
    if len(sys.argv) != 4:
        sys.exit(__doc__)
    main(*sys.argv[1:])
