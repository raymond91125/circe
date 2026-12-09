"""Emit per-neuron ionotropic-receptor (LGIC) expression from the Morillo 2025 atlas (mmc12).

The male substrate for Part C's predicted chemical-synapse sign (see issue #110 and
``docs/proposals/contactome-and-signed-functional.md`` -> "Follow-on: a male signed connectome").
CeNGEN is hermaphrodite-only, so the male signed connectome needs a male ionotropic-receptor
expression layer; Morillo 2025 mmc12 (the genome-wide single-nucleus atlas) is the only male
source. Reads sheets ``HermThr1(0.5%)`` / ``MaleThr1(0.5%)`` -- SCT-normalized mean expression per
**cluster** column x gene row -- and emits ``cell,gene_symbol,wbgene`` for expressed cells, the
exact format of the CeNGEN ionotropic layer (``../cengen-ionotropic-receptors/
ionotropic_receptor_expression.csv``) so it drops straight into the Part C sign engine.

Gene universe: the **audited** ionotropic catalog is the single source of truth
(``../cengen-ionotropic-receptors/ionotropic_receptor_genes.csv``, 64 rows / 62 WBGene, incl. the
ggr-1/2/3 and lgc-57/58 corrections from PRs #106/#108). Of its 64 symbols, **58 are present in
mmc12**; the other 6 fall below mmc12's 0.5% gene-inclusion threshold and get no male call (listed
in MANIFEST.md). No new gene list is curated here.

Binarization cutoff (calibrated, ionotropic-specific)
-----------------------------------------------------
Ionotropic receptors (LGICs) are a different gene class than the NPP-GPCRs, so they get their
**own** CeNGEN-calibrated cutoff (the NPP-GPCR T=0.0491 is not transferable). The Morillo-herm SCT
value is thresholded at **T = 0.054361**, the **prevalence-matched** cutoff: the value that makes
the Morillo-herm positive rate equal CeNGEN threshold-4 hermaphrodite prevalence (12.14%) over the
58 ionotropic genes and the mmc12 clusters that map 1:1 to a CeNGEN-profiled CIRCE cell
(AUC = 0.865; precision = recall = 0.537 at T).

Prevalence-matching (not max-F1) was chosen deliberately: CIRCE's documented Part C limitation is
**over-calling broadly-expressed anion channels (GluCls) -> excess inhibitory/complex**, and the
max-F1 cutoff (T=0.0333) over-calls expression (17.8% vs 12.1% prevalence), feeding exactly that
failure mode. Prevalence-matching holds the male layer at the same detection stringency as the
hermaphrodite CeNGEN layer, keeping the two connectomes comparable -- the whole point of building
the male layer. The *same* T transfers to the male sheet (shared platform / pipeline /
normalization). The modest precision reflects snRNA detecting low-level receptor transcripts below
CeNGEN's stringent threshold-4 -- a caveat for any sign edges derived from this layer, not for the
expression records themselves. See MANIFEST.md and the proposal doc.

Resolution & labels
-------------------
mmc12 is **cluster-level** (145 clusters; row 1 = cluster number, row 2 = annotation). Same
reconciliation policy as ``build_receptor_expression.py``: merged clusters (``/`` or ``,``) and
non-neuronal / ungroundable grouping columns are dropped; ventral-cord classes are aliased to
CIRCE's ``-n`` names; kept labels (an individual cell or a neuron class) are expanded to member
cells. Consequence: neurons appearing only inside a merged cluster get no call from this layer.

    MORILLO_MMC12=/path/to/mmc12.xlsx python -I build_ionotropic_receptor_expression.py
    # or: python -I build_ionotropic_receptor_expression.py /path/to/mmc12.xlsx
"""

from __future__ import annotations

import csv
import json
import os
import sys
from pathlib import Path

import openpyxl

HERE = Path(__file__).resolve().parent
CATALOG = HERE.parent / "cengen-ionotropic-receptors" / "ionotropic_receptor_genes.csv"
NEURONS_JSON = HERE.parent / "neuron-graph" / "neurons.json"
GROUPINGS_CSV = HERE / "morillo_groupings.csv"

#: Calibrated, prevalence-matched ionotropic binarization cutoff (see module docstring).
CUTOFF_T = 0.054361

#: mmc12 sheet -> (sex, output filename).
SHEETS = {
    "HermThr1(0.5%)": ("hermaphrodite", "morillo_herm_ionotropic_receptor_expression.csv"),
    "MaleThr1(0.5%)": ("male", "morillo_male_ionotropic_receptor_expression.csv"),
}

#: Morillo ventral-cord class label -> CIRCE ``-n`` class name.
ALIAS = {"VB": "VBn", "VC": "VCn", "VD": "VDn", "DA": "DAn", "DB": "DBn", "AS": "ASn"}

#: Non-neuronal and ungroundable grouping labels dropped outright (matched case-insensitively).
DROP_LABELS = {
    s.lower()
    for s in (
        "Intestine",
        "Int.",
        "Sperm",
        "Spermatheca",
        "Hypodermis",
        "Hyp.2",
        "Pharynx",
        "Excretory Cell",
        "Excretory cell",
        "Ex. C.",
        "Ex. C",
        "Musc.",
        "Mechanosensory Neurons",
        "Motor Neurons",
        "M neurons",
        "I Neurons",
        "I neurons",
        "Touch Neurons",
    )
}


def load_grouping_labels() -> set[str]:
    with open(GROUPINGS_CSV, newline="") as f:
        return {r["label"].strip() for r in csv.DictReader(f)}


GROUPINGS = load_grouping_labels()


def keep(label: str) -> bool:
    """True if a label is a single groundable neuron/class OR a serial-homolog grouping."""
    if label in GROUPINGS:
        return True
    if "/" in label or "," in label:
        return False
    if label.startswith("Male "):
        return False
    return label.lower() not in DROP_LABELS


def load_catalog() -> dict[str, str]:
    """symbol -> wbgene, from the audited ionotropic catalog (single source of truth)."""
    with open(CATALOG, newline="") as f:
        return {r["symbol"].strip(): r["wbgene"].strip() for r in csv.DictReader(f)}


def load_cells() -> tuple[set[str], dict[str, list[str]]]:
    neurons = json.load(open(NEURONS_JSON))
    by_name = {n["name"] for n in neurons}
    cls2cells: dict[str, list[str]] = {}
    for n in neurons:
        cls2cells.setdefault(n["classes"], []).append(n["name"])
    return by_name, cls2cells


def mmc12_path() -> Path:
    if len(sys.argv) > 1:
        return Path(sys.argv[1]).expanduser()
    env = os.environ.get("MORILLO_MMC12")
    if env:
        return Path(env).expanduser()
    sys.exit("usage: python -I build_ionotropic_receptor_expression.py <mmc12.xlsx>")


def read_sheet(wb, sheet, sym2wb, by_name, cls2cells) -> list[tuple[str, str, str]]:
    """(cell, gene_symbol, wbgene) for every kept cluster x gene whose SCT value exceeds the
    cutoff, expanded cluster-label -> CIRCE member cells."""
    ws = wb[sheet]
    it = ws.iter_rows(values_only=True)
    next(it)  # row 1: cluster numbers
    labels = [str(c).strip() if c is not None else "" for c in next(it)[1:]]  # row 2: annotations
    out: set[tuple[str, str, str]] = set()
    for row in it:
        if row[0] is None:
            continue
        sym = str(row[0]).strip()
        if sym not in sym2wb:
            continue
        for i, raw in enumerate(labels):
            if not raw or not keep(raw):
                continue
            v = row[i + 1]
            val = float(v) if isinstance(v, (int, float)) else 0.0
            if val <= CUTOFF_T:
                continue
            lab = ALIAS.get(raw, raw)
            cells = [lab] if lab in by_name else cls2cells.get(lab, [])
            for cell in cells:
                out.add((cell, sym, sym2wb[sym]))
    return sorted(out)


def main() -> None:
    path = mmc12_path()
    sym2wb = load_catalog()
    by_name, cls2cells = load_cells()
    wb = openpyxl.load_workbook(path, read_only=True, data_only=True)
    for sheet, (sex, fname) in SHEETS.items():
        rows = read_sheet(wb, sheet, sym2wb, by_name, cls2cells)
        with open(HERE / fname, "w", newline="") as f:
            w = csv.writer(f)
            w.writerow(["cell", "gene_symbol", "wbgene"])
            w.writerows(rows)
        cells = sorted({c for c, _, _ in rows})
        genes = sorted({g for _, g, _ in rows})
        print(f"wrote {fname}: {len(rows)} rows, {len(cells)} cells, {len(genes)} genes ({sex})")
    wb.close()


if __name__ == "__main__":
    main()
