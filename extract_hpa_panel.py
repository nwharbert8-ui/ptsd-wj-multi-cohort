# -*- coding: utf-8 -*-
"""
Pipeline: Extract a published leukocyte lineage marker panel from the Human Protein Atlas
Author: Drake H. Harbert (D.H.H.)
Affiliation: Inner Architecture LLC, Canton, OH
ORCID: 0009-0007-7740-3616
Date: 2026-11-06

Description:
    Builds an independent, citable leukocyte marker panel for the cell-type adjustment,
    so that the primary adjustment does not rest on a list assembled for this study.

    Source: the Human Protein Atlas Blood Atlas (Uhlen et al., 2019, Science 366:eaax9198),
    which classifies every protein-coding gene by blood lineage specificity from sorted
    immune cell populations. Genes classified "Lineage enriched" are taken for each of the
    six lineages HPA defines: granulocytes, T-cells, B-cells, dendritic cells, monocytes
    and NK-cells.

    The selection rule is the HPA classification itself. No threshold, ranking or cap is
    applied here, so the panel carries no tuning parameter of ours; it is whatever HPA
    publishes. The lineage partition differs deliberately from the study-assembled panel,
    which splits T cells into CD4 and CD8 and has no dendritic cell population. An
    independent partition is more informative as a check than a near-copy would be.

    Input is the HPA bulk release, which is downloaded separately and passed as an
    argument. It is third-party data and is read, not executed.

Dependencies: none beyond the standard library
Input:  path to proteinatlas.tsv.zip (argument 1), from
        https://www.proteinatlas.org/download/proteinatlas.tsv.zip
Output: hpa_blood_lineage_panel.json
"""
import sys
import os
import json
import csv
import io
import zipfile
import hashlib
import time

LINEAGE_COL = "RNA blood lineage specificity"
NTPM_COL = "RNA blood lineage specific nTPM"
SCORE_COL = "RNA blood lineage specificity score"
GENE_COL = "Gene"
ENRICHED = "Lineage enriched"

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "hpa_blood_lineage_panel.json")

CITATION = ("Uhlen, M., Karlsson, M.J., Zhong, W., et al., 2019. A genome-wide "
            "transcriptomic analysis of protein-coding genes in human blood cells. "
            "Science 366, eaax9198. doi: 10.1126/science.aax9198")


def main():
    if len(sys.argv) < 2:
        sys.exit("usage: python extract_hpa_panel.py <path to proteinatlas.tsv.zip>")
    src = sys.argv[1]
    if not os.path.exists(src):
        sys.exit(f"not found: {src}")

    with open(src, "rb") as fh:
        digest = hashlib.md5(fh.read()).hexdigest()

    panel, scores = {}, {}
    z = zipfile.ZipFile(src)
    member = z.namelist()[0]
    with z.open(member) as fh:
        rd = csv.reader(io.TextIOWrapper(fh, encoding="utf-8", errors="replace"),
                        delimiter="\t")
        hdr = next(rd)
        gi, li = hdr.index(GENE_COL), hdr.index(LINEAGE_COL)
        ni, si = hdr.index(NTPM_COL), hdr.index(SCORE_COL)
        n_genes = 0
        for row in rd:
            n_genes += 1
            if row[li] != ENRICHED:
                continue
            gene = row[gi].strip()
            if not gene:
                continue
            try:
                score = float(row[si])
            except (ValueError, IndexError):
                score = 0.0
            for part in row[ni].split(";"):
                if ":" not in part:
                    continue
                lineage = part.split(":")[0].strip()
                panel.setdefault(lineage, set()).add(gene)
                scores[(lineage, gene)] = score

    # deterministic order: descending HPA specificity score, then gene symbol
    ordered = {}
    for lineage, genes in panel.items():
        ordered[lineage] = sorted(genes, key=lambda g: (-scores[(lineage, g)], g))

    payload = {
        "panel_name": "HPA blood lineage enriched",
        "source": "Human Protein Atlas Blood Atlas",
        "citation": CITATION,
        "source_url": "https://www.proteinatlas.org/download/proteinatlas.tsv.zip",
        "source_file": os.path.basename(src),
        "source_md5": digest,
        "retrieved": time.strftime("%Y-%m-%d"),
        "selection_rule": (
            "All genes with RNA blood lineage specificity equal to 'Lineage enriched', "
            "assigned to each lineage named in RNA blood lineage specific nTPM. No "
            "threshold, ranking or cap applied by this study. Genes ordered by the HPA "
            "lineage specificity score for reproducibility only."),
        "n_genes_scanned": n_genes,
        "n_lineages": len(ordered),
        "counts": {k: len(v) for k, v in sorted(ordered.items())},
        "panel": {k: ordered[k] for k in sorted(ordered)},
    }
    with open(OUT, "w") as fh:
        json.dump(payload, fh, indent=2)

    print(f"scanned {n_genes:,} genes from {member}")
    print(f"md5 of source archive: {digest}")
    print(f"\n{len(ordered)} lineages:")
    for k in sorted(ordered):
        head = ", ".join(ordered[k][:6])
        print(f"   {k:<18} {len(ordered[k]):>5} genes   top: {head}")
    print(f"\n-> {OUT}")


if __name__ == "__main__":
    main()
