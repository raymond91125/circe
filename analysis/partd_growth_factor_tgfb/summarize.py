"""Summarise the curated growth-factor (IIS + TGF-beta) + mechanosensory layer (Part D D3).

Reads the built graph (outputs/connectome.json) and emits results.json: the curated pair counts by
pathway, the edge counts by connection type / pathway / axis, and the participating cells.
Deterministic — pure tallying over the committed build.

    uv run python analysis/partd_growth_factor_tgfb/summarize.py
"""

from __future__ import annotations

import json
from collections import Counter
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
CONNECTOME = REPO / "outputs" / "connectome.json"
GF_DATASETS = {"curated_rtk_tgfb", "curated_mechanosensory"}


def _strip(s: str) -> str:
    return s.split("/")[-1]


def main() -> None:
    graph = json.loads(CONNECTOME.read_text())
    pairs = graph.get("growth_factor_receptor_pairs", [])
    out: dict = {
        "pairs": {
            "total": len(pairs),
            "by_pathway": dict(sorted(Counter(p["pathway"] for p in pairs).items())),
            "iis_roles": dict(
                sorted(Counter(p["ligand_role"] for p in pairs if p["pathway"] == "IIS").items())
            ),
        }
    }

    edges = [c for c in graph["connections"] if _strip(c["dataset"]) in GF_DATASETS]
    by_axis: Counter = Counter()
    for c in edges:
        ev = c["evidence"][0]["value"] if c.get("evidence") else ""
        # value is "{pathway}[: mediator] ({citation})"; drop the citation, then take the pathway
        pathway = ev.split(" (")[0].split(":", 1)[0]
        by_axis[pathway] += 1
    out["edges"] = {
        "total": len(edges),
        "by_connection_type": dict(sorted(Counter(c["connection_type"] for c in edges).items())),
        "by_pathway": dict(sorted(by_axis.items())),
    }
    tissue = {"hyp7", "int", "body_wall_muscle"}
    out["edges"]["end_organ_targets"] = dict(
        sorted(Counter(_strip(c["post"]) for c in edges if _strip(c["post"]) in tissue).items())
    )
    out["edges"]["sources"] = sorted({_strip(c["pre"]) for c in edges})

    (Path(__file__).parent / "results.json").write_text(json.dumps(out, indent=2) + "\n")
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
