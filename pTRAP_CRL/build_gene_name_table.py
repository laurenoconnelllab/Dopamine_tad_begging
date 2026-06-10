#!/usr/bin/env python3
"""
Build an ANN-ID -> gene-name lookup table from the MAKER GFF of the
Ranitomeya imitator (PO2745 dovetail) genome.

The genome alignment counts (featureCounts) are keyed on MAKER IDs such as
`ANN33359` (gene) or `ANN33359-RA` (mRNA). The human-readable gene symbol is
not the ID; it lives in the `Note=` attribute, e.g.

    ID=ANN33359;Note=Similar to G0S2: G0/G1 switch protein 2 (Homo sapiens OX%3D9606)

This script parses every gene / mRNA / tRNA feature, extracts the symbol and
description from the Note field, and writes a tidy TSV with one row per ID so it
can be joined onto a counts matrix by either the gene ID or the mRNA ID.

Usage:
    python build_gene_name_table.py INPUT.gff OUTPUT.tsv

Output columns:
    id            MAKER ID exactly as in the GFF (e.g. ANN33359 or ANN33359-RA)
    parent        parent gene ID for mRNA/tRNA rows (else same as id)
    feature       gene | mRNA | tRNA
    gene_symbol   homology-derived symbol (e.g. G0S2) or "" if unknown
    description   full description text or "Protein of unknown function"
    named         True if a real symbol was recovered, else False
"""

import re
import sys
import urllib.parse

# Attributes are URL-escaped in the GFF (e.g. OX%3D9606). Unescape before parsing.
NOTE_RE = re.compile(r"(?:^|;)Note=([^;]*)")
ID_RE = re.compile(r"(?:^|;)ID=([^;]*)")
PARENT_RE = re.compile(r"(?:^|;)Parent=([^;]*)")

# "Similar to SYMBOL: long description (Species ...)"  ->  capture SYMBOL + desc
SIMILAR_RE = re.compile(r"^Similar to\s+([^:]+):\s*(.*)$")

WANTED = {"gene", "mRNA", "tRNA"}


def parse_note(note):
    """Return (gene_symbol, description, named) from a Note value."""
    note = urllib.parse.unquote(note).strip()
    m = SIMILAR_RE.match(note)
    if m:
        symbol = m.group(1).strip()
        # Drop the trailing "(Homo sapiens OX=9606)" species/source qualifier.
        desc = re.sub(r"\s*\([^)]*\)\s*$", "", m.group(2)).strip()
        return symbol, desc, True
    # No homology hit (e.g. "Protein of unknown function") -> no symbol.
    return "", note, False


def attr(regex, attrs):
    m = regex.search(attrs)
    return m.group(1) if m else ""


def main(in_path, out_path):
    n_total = n_named = 0
    with open(in_path) as fh, open(out_path, "w") as out:
        out.write("id\tparent\tfeature\tgene_symbol\tdescription\tnamed\n")
        for line in fh:
            if line.startswith("#") or "\t" not in line:
                continue
            cols = line.rstrip("\n").split("\t")
            if len(cols) < 9:
                continue
            feature = cols[2]
            if feature not in WANTED:
                continue
            attrs = cols[8]
            fid = attr(ID_RE, attrs)
            if not fid:
                continue
            parent = attr(PARENT_RE, attrs) or fid
            note_m = NOTE_RE.search(attrs)
            symbol, desc, named = parse_note(note_m.group(1)) if note_m else ("", "", False)
            out.write(f"{fid}\t{parent}\t{feature}\t{symbol}\t{desc}\t{named}\n")
            n_total += 1
            n_named += int(named)

    pct = 100 * n_named / n_total if n_total else 0
    sys.stderr.write(
        f"Wrote {n_total} features to {out_path}\n"
        f"  named (real symbol): {n_named} ({pct:.1f}%)\n"
        f"  unknown function:    {n_total - n_named}\n"
    )


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    main(sys.argv[1], sys.argv[2])
