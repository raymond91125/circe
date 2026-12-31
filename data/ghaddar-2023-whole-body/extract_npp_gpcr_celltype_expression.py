#!/usr/bin/env python3
"""Extract per-cell-type NPP/GPCR expression from the Ghaddar 2023 whole-body atlas.

Reads the annotated AnnData atlas object ``cds_baseline_post_sub.h5ad`` (Ghaddar et al.
2023, *Whole-body gene expression atlas of an adult metazoan*, Sci Adv; Zenodo
10.5281/zenodo.7957281 -- NOT committed here, see MANIFEST.md for the pinned download) and
writes, for CIRCE's neuropeptide/monoamine target genes only, the per-cell-type
**percent-of-cells-expressing** quantity exactly as the atlas authors define it:

    a cell expresses a gene  <=>  its (decontaminated) count >= 1
    per cell type:  n_expressing = #cells with count>=1 ,  over n_cells of that type

(authors' notebook 004 ``create_scaled_TPM_and_percent_cells_expressed_matrices``:
``rowSums(exprs >= 1) / ncol(exprs) * 100``). This is a one-time vendoring step; the small
CSV it writes is the committed artifact the CIRCE build reads (the build does the
tissue-group aggregation + cutoff binarisation). The target gene set is CIRCE's own
NPP ligands + NP GPCRs (``ripoll-2023-neuropeptide/mechanistic/np_genes.csv``) + monoamine
receptors (``ripoll-2023-monoamine/mechanistic/monoamine_receptor_genes.csv``); the atlas
``.var`` is indexed by WBGene, giving a clean join.

Deterministic (sorted output; no network). Run ephemerally -- anndata is not a CIRCE dep:

    uv run --with anndata --with scipy python \
        data/ghaddar-2023-whole-body/extract_npp_gpcr_celltype_expression.py \
        /path/to/cds_baseline_post_sub.h5ad
"""

from __future__ import annotations

import csv
import sys
from collections import defaultdict
from pathlib import Path

import anndata as ad
import numpy as np
import scipy.sparse as sp

HERE = Path(__file__).resolve().parent
DATA = HERE.parent
OUT = HERE / "npp_gpcr_celltype_expression.csv"

GENE_SOURCES = [
    (DATA / "ripoll-2023-neuropeptide/mechanistic/np_genes.csv", "wbgene", "symbol", "category"),
    (
        DATA / "ripoll-2023-monoamine/mechanistic/monoamine_receptor_genes.csv",
        "wbgene",
        "symbol",
        "category",
    ),
]


def load_targets() -> dict[str, tuple[str, str]]:
    """WBGene (bare) -> (gene_symbol, category) for the NPP/GPCR target set."""
    targets: dict[str, tuple[str, str]] = {}
    for path, wbcol, symcol, catcol in GENE_SOURCES:
        with open(path, newline="") as f:
            for row in csv.DictReader(f):
                wb = row[wbcol].split(":")[-1].strip()
                if wb.startswith("WBGene"):
                    targets.setdefault(wb, (row[symcol].strip(), row[catcol].strip()))
    return targets


def main(h5ad_path: str) -> None:
    targets = load_targets()
    adata = ad.read_h5ad(h5ad_path, backed="r")
    var_ids = set(adata.var["id"].astype(str).values)
    present = [wb for wb in targets if wb in var_ids]
    missing = sorted(set(targets) - var_ids)
    if missing:
        print(f"WARNING: {len(missing)} target genes absent from atlas: {missing}", file=sys.stderr)

    sub = adata[:, present].to_memory()
    xcsr = (sub.X.tocsr() if sp.issparse(sub.X) else sp.csr_matrix(sub.X)).copy()
    cell_type = sub.obs["assigned_cell_type"].astype(str).values
    group = sub.obs["cell_type_group"].astype(str).values
    genes = sub.var["id"].astype(str).values

    group_of: dict[str, str] = {}
    rows_by_ct: dict[str, list[int]] = defaultdict(list)
    for i, ct in enumerate(cell_type):
        group_of.setdefault(ct, group[i])
        rows_by_ct[ct].append(i)

    out: list[tuple] = []
    for ct, idx in rows_by_ct.items():
        n = len(idx)
        n_expr = np.asarray((xcsr[idx, :] >= 1).sum(axis=0)).ravel()
        for j, wb in enumerate(genes):
            sym, cat = targets[wb]
            out.append((ct, group_of[ct], wb, sym, cat, n, int(n_expr[j])))

    out.sort(key=lambda r: (r[0], r[2]))
    with open(OUT, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(
            [
                "assigned_cell_type",
                "cell_type_group",
                "wbgene",
                "gene_symbol",
                "category",
                "n_cells",
                "n_expressing",
            ]
        )
        w.writerows(out)
    print(
        f"wrote {OUT} : {len(out)} rows "
        f"({len(rows_by_ct)} cell types x {len(genes)} genes; {len(missing)} genes missing)",
        file=sys.stderr,
    )


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit("usage: extract_npp_gpcr_celltype_expression.py <cds_baseline_post_sub.h5ad>")
    main(sys.argv[1])
