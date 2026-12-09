"""Derive the ionotropic-receptor binarization cutoff for Morillo mmc12, calibrated against CeNGEN
threshold-4 hermaphrodite calls. Read-only: prints the cutoff and its fit metrics, writes nothing.
Reproduces the T = 0.054361 used by ``build_ionotropic_receptor_expression.py``.

Method (same family as the NPP-GPCR calibration in the proposal doc, applied to the LGIC gene
class): over the 58 ionotropic catalog genes present in mmc12 and the mmc12 clusters that map 1:1 to
a CeNGEN-profiled CIRCE cell, treat the Morillo-herm SCT value as a score for the binary CeNGEN
threshold-4 call. Report AUC, the max-F1 cutoff, and the **prevalence-matched** cutoff (the value
whose positive rate equals CeNGEN prevalence) — the one adopted, because over-calling expression
feeds Part C's known GluCl anion over-call. Run isolated (mmc12 is an untrusted download):

    uv run python -I calibrate_ionotropic_cutoff.py /path/to/mmc12.xlsx
"""

from __future__ import annotations

import csv
import json
import sys
from collections import defaultdict
from pathlib import Path

import openpyxl

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
CENGEN = REPO / "data" / "cengen-ionotropic-receptors"


def load_gold():
    genes = {r["symbol"] for r in csv.DictReader(open(CENGEN / "ionotropic_receptor_genes.csv"))}
    cell_calls = defaultdict(set)
    for r in csv.DictReader(open(CENGEN / "ionotropic_receptor_expression.csv")):
        cell_calls[r["cell"]].add(r["gene_symbol"])
    profiled = set()
    for r in csv.DictReader(open(CENGEN / "cengen_class_map.csv")):
        profiled.update(r["cells"].split(";"))
    return genes, cell_calls, profiled


def load_cells():
    neurons = json.load(open(REPO / "data" / "neuron-graph" / "neurons.json"))
    by_name = {n["name"] for n in neurons}
    cls2cells = defaultdict(list)
    for n in neurons:
        cls2cells[n["classes"]].append(n["name"])
    return by_name, cls2cells


GROUPINGS = {r["label"].strip() for r in csv.DictReader(open(HERE / "morillo_groupings.csv"))}
ALIAS = {"VB": "VBn", "VC": "VCn", "VD": "VDn", "DA": "DAn", "DB": "DBn", "AS": "ASn"}
DROP = {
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


def keep(label):
    if label in GROUPINGS:
        return True
    if "/" in label or "," in label:
        return False
    if label.startswith("Male "):
        return False
    return label.lower() not in DROP


def main():
    mmc12 = Path(sys.argv[1]).expanduser()
    genes, cell_calls, profiled = load_gold()
    by_name, cls2cells = load_cells()

    wb = openpyxl.load_workbook(mmc12, read_only=True, data_only=True)
    ws = wb["HermThr1(0.5%)"]
    it = ws.iter_rows(values_only=True)
    next(it)
    labels = [str(c).strip() if c is not None else "" for c in next(it)[1:]]
    pairs = []  # (sct_value, gold_bool)
    seen = set()
    for row in it:
        if row[0] is None:
            continue
        sym = str(row[0]).strip()
        if sym not in genes:
            continue
        seen.add(sym)
        for i, raw in enumerate(labels):
            if not raw or not keep(raw):
                continue
            lab = ALIAS.get(raw, raw)
            cells = [lab] if lab in by_name else cls2cells.get(lab, [])
            v = row[i + 1]
            val = float(v) if isinstance(v, (int, float)) else 0.0
            for cell in cells:
                if cell in profiled:
                    pairs.append((val, sym in cell_calls.get(cell, set())))
    wb.close()

    n = len(pairs)
    npos = sum(1 for _, g in pairs if g)
    vals = sorted({v for v, _ in pairs if v > 0})
    cands = [0.5 * (a + b) for a, b in zip(vals, vals[1:])]

    def f1(T):
        tp = sum(1 for v, g in pairs if v > T and g)
        fp = sum(1 for v, g in pairs if v > T and not g)
        fn = sum(1 for v, g in pairs if v <= T and g)
        p = tp / (tp + fp) if tp + fp else 0.0
        r = tp / (tp + fn) if tp + fn else 0.0
        return 2 * p * r / (p + r) if p + r else 0.0

    P = [v for v, g in pairs if g]
    N = [v for v, g in pairs if not g]
    auc = sum((1 if a > b else 0.5 if a == b else 0) for a in P for b in N) / (len(P) * len(N))
    best_f1 = max(cands, key=f1)
    prev_matched = min(cands, key=lambda T: abs(sum(1 for v, _ in pairs if v > T) - npos))

    print(
        f"genes present in mmc12: {len(seen)} | matched pairs: {n} | CeNGEN positives: {npos} "
        f"({npos / n:.4f})"
    )
    print(f"AUC = {auc:.3f}")
    print(f"max-F1 cutoff          T = {best_f1:.6f}  (F1 {f1(best_f1):.3f}, over-calls)")
    print(
        f"prevalence-matched cutoff T = {prev_matched:.6f}  <-- adopted "
        f"(positive rate {sum(1 for v, _ in pairs if v > prev_matched) / n:.4f})"
    )


if __name__ == "__main__":
    main()
