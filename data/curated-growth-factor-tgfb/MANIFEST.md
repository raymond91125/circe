# Curated growth-factor (IIS + TGF-β) and mechanosensory layer — Part D D3

Hand-curated, literature-grounded ligand→receptor pairs and directed edges for the *non-GPCR*
endocrine and mechanosensory signalling axes of *C. elegans* — the ones that are **invisible to the
Beets neuropeptide–GPCR map** (DAF-2 is a receptor tyrosine kinase; DAF-1/DAF-4/SMA-6 are TGF-β
serine/threonine kinases; TRP-4 is a mechanotransduction channel), so they are **curated, not
derived**. Consumed by `ingest/growth_factor.py` → `build/assemble.py` (datasets
`curated_rtk_tgfb`, `curated_mechanosensory`; connection types `neuroendocrine`, `mechanosensory`;
entity `GrowthFactorReceptorPair`).

## Files

| file | contents |
|---|---|
| `genes.csv` | the 19 ligand/receptor genes, WBGene-grounded (`symbol, wbgene, category, wbgene_source`) |
| `ligand_receptor_pairs.csv` | 16 curated pairs (`pathway, ligand, receptor, receptor_kind, ligand_role, citation`) |
| `edges.csv` | 91 curated directed edges (`source, target, connection_type, pathway, ligand, receptor, mechanism, citation`) |

## Gene grounding (authoritative, deterministic)

All 19 WBGene ids were resolved against the **pinned WormBase WS298 `geneIDs` flatfile** (the method
in the `wbgene-grounding-method` note — *not* mygene/NCBI, which mis-resolve aliases), each confirmed
`status == Live`:

- Source: `https://ftp.ebi.ac.uk/pub/databases/wormbase/releases/WS298/species/c_elegans/PRJNA13758/annotation/c_elegans.PRJNA13758.WS298.geneIDs.txt.gz`
- sha256 `d87c69d1cabc03dc3e0d76b98944fecd952734f1010073b8d84c0970cda19346` (untrusted download, not vendored)

Receptors: `daf-2` (WBGene00000898, RTK), `daf-1` (00000897), `daf-4` (00000900), `sma-6`
(00004860) — TGF-β; `trp-4` (00006616) — mechanochannel. Ligands: `daf-7` (00000903), `dbl-1`
(00000936), `daf-28` (00000920), `ins-1/3/4/6/7/9/17/19/32/37/39`.

## Curated pairs — biochemistry (16)

**IIS (RTK):** 11 insulin-like peptides → `daf-2`. Agonists `daf-28, ins-3, ins-4, ins-6, ins-7,
ins-9, ins-19, ins-32`; antagonists `ins-1, ins-17, ins-37, ins-39`. Agonist/antagonist assignments
from the systematic study of Fernandes de Abreu et al. 2014 (PLoS Genet 10:e1004225), with Pierce
et al. 2001 (`ins-1`), Murphy et al. 2003 (`ins-7`), Li et al. 2003 / Cornils et al. 2011. DAF-2 is
the **sole** insulin/IGF receptor (40 ILPs total in the genome; the functionally-validated subset is
curated here).

**TGF-β dauer:** `daf-7` → `daf-1` (type I) + `daf-4` (type II) heterotetramer (Georgi 1990; Estevez
1993; Gunther 2000). **TGF-β BMP (Sma/Mab):** `dbl-1` → `sma-6` (type I) + `daf-4` (type II, the
shared type-II receptor) (Krishna 1999; Yoshida 2001).

## Curated edges — concrete, classic-paper (91)

Each edge has a specific source and target cell/tissue and a primary citation (the "concrete
cell-level, classic papers only" curation scope). Receptor breadth (DAF-2, DAF-4 are near-ubiquitous)
is deliberately **not** encoded as diffuse "X→everywhere" edges.

| axis | edges | source → target | citation |
|---|---|---|---|
| IIS relay | 4 | ASI → ASJ (INS-6 → DAF-2) | Cornils 2011 Development 138:1183 |
| TGF-β dauer | 8 | ASI → RIM, ASI → RIC (DAF-7 → DAF-1/DAF-4) | Ren 1996 Science 274:1389; Greer 2008 Curr Biol 18:1098 |
| TGF-β BMP (body size) | 39 | ventral-cord motor neurons (DA/DB/VA/VB) → hyp7 (DBL-1 → SMA-6/DAF-4) | Suzuki 1999 Development 126:241; Wang 2002 Development 129:4989 |
| TGF-β BMP (immunity) | 39 | ventral-cord motor neurons → intestine (DBL-1 → SMA-6/DAF-4) | Mallo 2002 Curr Biol 12:1209 |
| mechanosensory | 1 | body-wall musculature → DVA (TRP-4 proprioception) | Li 2006 Nature 440:684 |

Left/right source and target cells are enumerated individually (humoral signalling is not
lateralised, so e.g. both ASIL and ASIR reach both RIML and RIMR). DBL-1 is expressed in the
ventral-cord motor neurons (Suzuki 1999), so all 39 DA/DB/VA/VB cells are sources.

## Minted end-organ cells (WBbt-grounded)

- `hyp7` → **WBbt:0005734** (hyp7 syncytium) — the DBL-1/BMP body-size + immunity target.
- `body_wall_muscle` → **WBbt:0005813** (body wall musculature) — the proprioceptive source.

## Scope / caveats

- **Curated potential, not observed synapses.** A distinct modality (`neuroendocrine` /
  `mechanosensory`), its own datasets, never merged with wired edges.
- **Hermaphrodite / adult.** No male-specific curation here.
- **Not exhaustive.** A conservative, high-confidence set of the textbook axes; the IIS/TGF-β
  pathways have many more context-specific interactions not encoded as fixed edges.
- Insulin→DAF-2 was explicitly moved here from D2 (it is not an NPP×GPCR pair).
