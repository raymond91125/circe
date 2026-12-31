# Curated growth-factor (IIS + TGF-β) and mechanosensory edges (Part D, D3)

The *non-GPCR* endocrine and mechanosensory signalling of *C. elegans* — the axes that are
mechanistically real but **invisible to every expression-derived layer in CIRCE**, because their
receptors are not GPCRs: DAF-2 is a receptor tyrosine kinase, DAF-1/DAF-4/SMA-6 are TGF-β
serine/threonine kinases, and TRP-4 is a mechanotransduction channel. The Beets peptide→GPCR map has
zero `ins-*`/`daf-28` rows, so these cannot be derived; they are **hand-curated from primary
literature** (`data/curated-growth-factor-tgfb/`).

Two KG datasets + a pair-entity table (regenerate numbers with
`uv run python analysis/partd_growth_factor_tgfb/summarize.py`):

| dataset | connection type | edges |
|---|---|---|
| `curated_rtk_tgfb` | `neuroendocrine` | **115** (90 D3 + 25 D3+) |
| `curated_mechanosensory` | `mechanosensory` | **21** (1 D3 + 20 D3+) |
| `GrowthFactorReceptorPair` entities | — | **16** pairs |

> **D3+ deepening (2026-12-31).** +45 cell-resolved edges beyond the conservative first cut
> (scoping: `docs/proposals/part-d-prospective-d4-male-d3-deepening.md`): IIS learning/dauer
> (URX↔RIA INS-7, AIA→ASER INS-1, amphid→intestine cohort), a **new DAF-7 source** (ASJ→RIM/RIC,
> pathogen avoidance), DBL-1 pharyngeal (M4→g1) and learning (AVA→hyp7), and proprioception
> (body-wall muscle → all 18 B-type motor neurons, Wen 2012; → PVD via MEC-10, Tao 2019). All
> endpoints were pre-grounded; IIS/TGF-β edges reuse the existing pairs; one new gene `mec-10`.

## The pairs — biochemistry (16)

A new KG entity (`GrowthFactorReceptorPair`, parallel to the Beets/Bentley pair entities), each
ligand/receptor WBGene-grounded (WS298 flatfiles):

- **IIS (RTK):** 11 insulin-like peptides → **DAF-2** (the sole insulin/IGF receptor). 8 agonists
  (`daf-28, ins-3, ins-4, ins-6, ins-7, ins-9, ins-19, ins-32`), 4 antagonists (`ins-1, ins-17,
  ins-37, ins-39`) — the functionally-validated subset (Fernandes de Abreu 2014; Pierce 2001;
  Murphy 2003). C. elegans is unusual in having *antagonist* insulins; encoding `ligand_role` keeps
  that.
- **TGF-β dauer:** `daf-7` → DAF-1 (type I) + DAF-4 (type II).
- **TGF-β BMP (Sma/Mab):** `dbl-1` → SMA-6 (type I) + DAF-4 (type II, the shared type-II receptor).

## The edges — concrete, classic-paper (91)

Curation scope: **a specific source AND target cell/tissue with a primary citation**; receptor
breadth (DAF-2/DAF-4 are near-ubiquitous) is deliberately *not* encoded as diffuse edges.

| axis | edges | relationship | citation |
|---|---|---|---|
| IIS relay | 4 | ASI → ASJ (INS-6 → DAF-2) | Cornils 2011 |
| TGF-β dauer | 8 | ASI → RIM, ASI → RIC (DAF-7 → DAF-1/DAF-4) | Ren 1996; Greer 2008 |
| TGF-β BMP · body size | 39 | DA/DB/VA/VB motor neurons → **hyp7** (DBL-1 → SMA-6/DAF-4) | Suzuki 1999; Wang 2002 |
| TGF-β BMP · immunity | 39 | DA/DB/VA/VB motor neurons → **intestine** (DBL-1 → SMA-6/DAF-4) | Mallo 2002 |
| mechanosensory | 1 | **body-wall musculature** → DVA (TRP-4 proprioception) | Li 2006 |

**DBL-1/BMP dominates (78 of 91 edges)** because DBL-1 is expressed across all 39 ventral-cord motor
neurons (Suzuki 1999), each reaching the adjacent hyp7 hypodermal syncytium (body size) and the
intestine (immunity). The IIS and DAF-7 edges are enumerated over L/R cell pairs (humoral signalling
is not lateralised). Two end-organ tissue nodes are minted and WBbt-grounded for these targets:
`hyp7` (WBbt:0005734) and `body_wall_muscle` (WBbt:0005813).

## What this is — and is not

- **Curated endocrine/mechanosensory *potential*, not observed synapses.** A distinct modality, its
  own connection types (`neuroendocrine` / `mechanosensory`) and datasets, never merged with wired
  edges — exactly as the predicted neuropeptide / monoamine layers.
- **Conservative and non-exhaustive.** Only the textbook, high-confidence axes with a specific
  source/target and a primary citation. The IIS and TGF-β pathways have many more context-dependent
  interactions that are *not* fixed wiring and are intentionally omitted rather than guessed.
- **Hermaphrodite / adult**, like the other Part D layers.
- **Why curated, not derived:** DAF-2 (RTK) and the TGF-β kinase receptors are not GPCRs, so these
  edges are structurally absent from the Beets map that powers the neuropeptide engine — this is the
  increment that completes "signalling to **and** from end organs" beyond the GPCR world.

## Prior art

The IIS and TGF-β pathways are among the most-studied in *C. elegans* (dauer, longevity, body size,
immunity). CIRCE's contribution is not new biology but a **grounded, machine-readable
ligand→receptor + edge encoding** with explicit WBGene/WBbt identifiers and per-edge citations,
sitting beside the expression-derived GPCR layers in one graph.
