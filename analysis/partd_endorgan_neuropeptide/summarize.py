"""Summarise the predicted end-organ ⇄ neuron neuropeptide + monoamine connectomes (Part D D2).

Reads the built graph (outputs/connectome.json) and emits results.json: per-cutoff NP edge tallies by
mode (end-organ→neuron / neuron→end-organ / end-organ↔end-organ), participating end organs, the
nesting check (5% ⊆ 2%), the end-organ substrate size, and the D2c monoamine end-organ-target tally.
Deterministic — pure set logic over the committed build, no randomness.

    uv run python analysis/partd_endorgan_neuropeptide/summarize.py
"""

from __future__ import annotations

import json
from collections import Counter
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
CONNECTOME = REPO / "outputs" / "connectome.json"
END_ORGANS = {"int", "HMC", "egg_laying_apparatus", "rectum", "GLR", "coelomocyte", "somatic_gonad"}
DATASETS = {
    2.0: "circe_derived_neuropeptide_endorgan_lr_p2",
    5.0: "circe_derived_neuropeptide_endorgan_lr_p5",
}


def _strip(s: str) -> str:
    return s.split("/")[-1]


def main() -> None:
    graph = json.loads(CONNECTOME.read_text())
    by_ds: dict[str, dict[tuple[str, str], float]] = {ds: {} for ds in DATASETS.values()}
    for c in graph["connections"]:
        ds = _strip(c["dataset"])
        if ds in by_ds:
            by_ds[ds][(_strip(c["pre"]), _strip(c["post"]))] = c["weight"]

    out: dict = {"cutoffs": {}}
    for cutoff, ds in DATASETS.items():
        edges = by_ds[ds]
        e2n = {e: w for e, w in edges.items() if e[0] in END_ORGANS and e[1] not in END_ORGANS}
        n2e = {e: w for e, w in edges.items() if e[0] not in END_ORGANS and e[1] in END_ORGANS}
        e2e = {e: w for e, w in edges.items() if e[0] in END_ORGANS and e[1] in END_ORGANS}
        sources = Counter(e[0] for e in edges if e[0] in END_ORGANS)
        targets = Counter(e[1] for e in edges if e[1] in END_ORGANS)
        out["cutoffs"][f"{cutoff:g}pct"] = {
            "dataset": ds,
            "edges": len(edges),
            "endorgan_to_neuron": len(e2n),
            "neuron_to_endorgan": len(n2e),
            "endorgan_to_endorgan": len(e2e),
            "end_organ_sources": dict(sorted(sources.items(), key=lambda kv: -kv[1])),
            "end_organ_targets": dict(sorted(targets.items(), key=lambda kv: -kv[1])),
            "weight_range": [min(edges.values()), max(edges.values())] if edges else [],
        }

    p2, p5 = by_ds[DATASETS[2.0]], by_ds[DATASETS[5.0]]
    out["nesting"] = {
        "p5_subset_of_p2": set(p5) <= set(p2),
        "p5_weights_le_p2": all(p5[e] <= p2[e] for e in p5),
        "edges_lost_2pct_to_5pct": len(set(p2) - set(p5)),
    }

    ge = [
        g
        for g in graph["gene_expressions"]
        if _strip(g["dataset"]) == "ghaddar_2023_endorgan_expression"
    ]
    out["substrate"] = {
        "gene_expression_records": len(ge),
        "cells": sorted({_strip(g["cell"]) for g in ge}),
    }

    # D2c — monoamine end-organ targets (asymmetric: neuron -> end organ only)
    ma_ds = {
        "2pct": "circe_derived_monoamine_endorgan_p2",
        "5pct": "circe_derived_monoamine_endorgan_p5",
    }
    ma_by_ds: dict[str, dict[tuple[str, str], float]] = {k: {} for k in ma_ds}
    for c in graph["connections"]:
        for k, ds in ma_ds.items():
            if _strip(c["dataset"]) == ds:
                ma_by_ds[k][(_strip(c["pre"]), _strip(c["post"]))] = c["weight"]
    out["monoamine"] = {}
    for k, edges in ma_by_ds.items():
        out["monoamine"][k] = {
            "dataset": ma_ds[k],
            "edges": len(edges),
            "producer_neurons": len({e[0] for e in edges}),
            "end_organ_targets": dict(sorted(Counter(e[1] for e in edges).items())),
        }

    (Path(__file__).parent / "results.json").write_text(json.dumps(out, indent=2) + "\n")
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
