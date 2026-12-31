"""Ghaddar 2023 whole-body atlas → tissue-group end-organ NPP/GPCR substrate (Part D, D2).

Reads the committed per-cell-type expression table
(``data/ghaddar-2023-whole-body/npp_gpcr_celltype_expression.csv``; see that dir's MANIFEST) and
aggregates the 180 fine atlas cell types to a **curated set of end-organ tissue groups**, binarising
each group's pooled percent-of-cells-expressing at a given cutoff. The result is the non-neuronal
expression substrate the Part C ``derive_neuropeptide_edges`` engine consumes to extend the predicted
neuropeptide connectome to end organs (D2).

Design decisions (see proposal §D2 and the data MANIFEST):

* **Tissue-group resolution.** Each end-organ node is one WBbt-grounded tissue, not a fine cell type —
  fully groundable and statistically robust (pooling many cells), at the cost of sub-tissue detail.
* **Curated, grounded node set.** Only the tissue groups that both (a) participate in the predicted
  network and (b) ground cleanly to a WBbt anatomical term are admitted, as ``END_ORGAN_TISSUES``.
  Two already exist as CIRCE cells (``int``, ``HMC``) and are reused; the rest are minted here.
* **Neuron exclusion.** The atlas bins the pharyngeal neuron ``M4`` under ``Pharynx``; it is excluded
  (it is already a CeNGEN neuron). All other cells of the admitted groups are non-neuronal.
* **Pooled percent-cells.** A group expresses a gene iff the fraction of *all* its cells with the
  atlas authors' ``count >= 1`` reaches the cutoff. Pooling dilutes subtype-specific expression — a
  deliberate, documented limitation of the tissue-group resolution.
"""

from __future__ import annotations

import csv
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path

#: Pharyngeal neuron the atlas mis-bins under the ``Pharynx`` group; excluded (already a CeNGEN neuron).
EXCLUDED_CELL_TYPES = frozenset({"M4"})


@dataclass(frozen=True)
class EndOrganTissue:
    """A curated end-organ tissue node: atlas group -> CIRCE cell (name + WBbt), reused or minted."""

    atlas_group: str
    cell_name: str
    wbbt_id: str
    #: True if the CIRCE cell already exists (reuse, don't mint); False if this layer mints it.
    reuse: bool


#: The curated, WBbt-grounded end-organ tissues admitted to D2 (the groups that participate in the
#: predicted network). ``int`` and ``HMC`` already exist in the graph and are reused.
END_ORGAN_TISSUES: tuple[EndOrganTissue, ...] = (
    EndOrganTissue("Intestine", "int", "WBbt:0005772", reuse=True),
    EndOrganTissue("Head mesodermal cell", "HMC", "WBbt:0004697", reuse=True),
    EndOrganTissue("Egg-laying apparatus", "egg_laying_apparatus", "WBbt:0008587", reuse=False),
    EndOrganTissue("Rectum", "rectum", "WBbt:0005773", reuse=False),
    EndOrganTissue("GLR cells", "GLR", "WBbt:0005176", reuse=False),
    EndOrganTissue("Coelomocytes", "coelomocyte", "WBbt:0005751", reuse=False),
    EndOrganTissue("Somatic gonad", "somatic_gonad", "WBbt:0005785", reuse=False),
)

_GROUP_TO_CELL = {t.atlas_group: t.cell_name for t in END_ORGAN_TISSUES}


@dataclass(frozen=True)
class AtlasRow:
    assigned_cell_type: str
    cell_type_group: str
    wbgene: str
    gene_symbol: str
    n_cells: int
    n_expressing: int


def read_atlas_rows(csv_path: Path) -> list[AtlasRow]:
    with open(csv_path, newline="") as f:
        return [
            AtlasRow(
                r["assigned_cell_type"],
                r["cell_type_group"],
                r["wbgene"],
                r["gene_symbol"],
                int(r["n_cells"]),
                int(r["n_expressing"]),
            )
            for r in csv.DictReader(f)
        ]


def derive_endorgan_expression(
    rows: list[AtlasRow], cutoff_percent: float
) -> dict[str, set[tuple[str, str]]]:
    """Binarise the curated end-organ tissues at ``cutoff_percent`` (pooled percent-cells).

    Returns ``cell_name -> {(gene_symbol, wbgene)}`` over the ``END_ORGAN_TISSUES`` only. A gene is
    expressed in a tissue iff, pooling all cells of its atlas group (minus ``EXCLUDED_CELL_TYPES``),
    ``100 * sum(n_expressing) / sum(n_cells) >= cutoff_percent``.
    """
    # per group: total cells (once per fine type), and per gene the summed n_expressing
    group_cells: dict[str, int] = defaultdict(int)
    seen_type: set[tuple[str, str]] = set()
    expr_sum: dict[tuple[str, str, str], int] = defaultdict(
        int
    )  # (group, wbgene, symbol) -> n_expr
    for r in rows:
        if r.cell_type_group not in _GROUP_TO_CELL or r.assigned_cell_type in EXCLUDED_CELL_TYPES:
            continue
        key = (r.cell_type_group, r.assigned_cell_type)
        if key not in seen_type:
            seen_type.add(key)
            group_cells[r.cell_type_group] += r.n_cells
        expr_sum[(r.cell_type_group, r.wbgene, r.gene_symbol)] += r.n_expressing

    out: dict[str, set[tuple[str, str]]] = defaultdict(set)
    for (group, wbgene, symbol), n_expr in expr_sum.items():
        total = group_cells[group]
        if total and 100.0 * n_expr / total >= cutoff_percent:
            out[_GROUP_TO_CELL[group]].add((symbol, wbgene))
    return dict(out)
