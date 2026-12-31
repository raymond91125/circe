"""Summarise the curated male copulatory-circuit monoamine layer (Part D D4).

Reads the built graph (outputs/connectome.json) and emits results.json: edge counts by pathway and
by monoamine, the participating sources/targets, and the minted male end-organ cells. Deterministic.

    uv run python analysis/partd_male_monoamine/summarize.py
"""

from __future__ import annotations

import json
from collections import Counter
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
CONNECTOME = REPO / "outputs" / "connectome.json"
DATASET = "curated_male_monoamine"


def _strip(s: str) -> str:
    return s.split("/")[-1]


def main() -> None:
    graph = json.loads(CONNECTOME.read_text())
    edges = [c for c in graph["connections"] if _strip(c["dataset"]) == DATASET]
    cells = {c["name"]: c for c in graph["cells"]}

    by_pathway: Counter = Counter()
    by_monoamine: Counter = Counter()
    for c in edges:
        val = c["evidence"][0]["value"] if c.get("evidence") else ""
        by_pathway[val.split(":", 1)[0]] += 1
        # "<pathway>: <monoamine>[-><receptor>] (<cite>)"
        mediator = val.split(": ", 1)[1].split(" (")[0] if ": " in val else ""
        by_monoamine[mediator.split("->")[0]] += 1

    out = {
        "edges": {
            "total": len(edges),
            "by_pathway": dict(sorted(by_pathway.items())),
            "by_monoamine": dict(sorted(by_monoamine.items())),
        },
        "sources": sorted({_strip(c["pre"]) for c in edges}),
        "targets": sorted({_strip(c["post"]) for c in edges}),
        "minted_cells": {
            n: {
                "anatomy": _strip(cells[n]["anatomy"]),
                "sexes": [_strip(s) for s in cells[n]["sexes"]],
            }
            for n in ("diagonal_muscle", "spicule_socket")
            if n in cells
        },
    }
    (Path(__file__).parent / "results.json").write_text(json.dumps(out, indent=2) + "\n")
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
