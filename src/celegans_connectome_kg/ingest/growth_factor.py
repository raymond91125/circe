"""Curated non-GPCR growth-factor / TGF-beta + mechanosensory layer (Part D, D3).

Reads the hand-curated, literature-grounded ligand-receptor pairs, genes, and directed edges of the
insulin/IGF (IIS), TGF-beta (DAF-7 dauer, DBL-1 BMP), and proprioceptive (TRP-4) axes
(``data/curated-growth-factor-tgfb/``). These receptors are **not** GPCRs, so the axes are invisible
to the Beets neuropeptide-GPCR map and are curated, not derived. See that directory's MANIFEST for
provenance and per-edge citations.
"""

from __future__ import annotations

import csv
from dataclasses import dataclass
from pathlib import Path


@dataclass(frozen=True)
class GrowthFactorGene:
    symbol: str
    wbgene: str
    category: str


@dataclass(frozen=True)
class GrowthFactorPair:
    pathway: str
    ligand: str
    receptor: str
    receptor_kind: str
    ligand_role: str
    citation: str


@dataclass(frozen=True)
class GrowthFactorEdge:
    source: str
    target: str
    connection_type: str
    pathway: str
    ligand: str
    receptor: str
    mechanism: str
    citation: str


def read_growth_factor_genes(csv_path: Path) -> dict[str, GrowthFactorGene]:
    with open(csv_path, newline="") as f:
        return {
            r["symbol"]: GrowthFactorGene(r["symbol"], r["wbgene"], r["category"])
            for r in csv.DictReader(f)
        }


def read_growth_factor_pairs(csv_path: Path) -> list[GrowthFactorPair]:
    with open(csv_path, newline="") as f:
        return [
            GrowthFactorPair(
                r["pathway"],
                r["ligand"],
                r["receptor"],
                r["receptor_kind"],
                r["ligand_role"],
                r["citation"],
            )
            for r in csv.DictReader(f)
        ]


def read_growth_factor_edges(csv_path: Path) -> list[GrowthFactorEdge]:
    with open(csv_path, newline="") as f:
        return [
            GrowthFactorEdge(
                r["source"],
                r["target"],
                r["connection_type"],
                r["pathway"],
                r["ligand"],
                r["receptor"],
                r["mechanism"],
                r["citation"],
            )
            for r in csv.DictReader(f)
        ]
