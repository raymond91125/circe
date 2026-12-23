# Morillo et al. 2025 — male neuropeptide expression

Per-neuron neuropeptide expression for **both sexes**, from the Morillo et al. 2025 adult male
single-nucleus RNA-seq atlas — the **male molecular counterpart** to the already-ingested Cook 2019
male *structural* connectome. Added to the KG as `Gene` + `GeneExpression` records, in two layers
kept at their native resolution (never pooled with CeNGEN) and scoped in
[`docs/proposals/morillo-2025-male-expression.md`](../../docs/proposals/morillo-2025-male-expression.md):

- **Phase A — ligands** (`morillo_2025_male`, `morillo_2025_hermaphrodite`): the FLP/NLP/INS
  neuropeptide ligands, **per neuron**, from supplement `mmc8`.
- **Phase B — receptors** (`morillo_2025_male_receptors`, `morillo_2025_hermaphrodite_receptors`):
  the NPP-GPCR receptors, **per cluster**, from the genome-wide supplement `mmc12`.
- **Phase C — derived connectome** (`morillo_2025_male_neuropeptide_lr`): together the two layers
  above let the first **male** neuropeptide connectome be *derived* in-build (the Ripoll-Sánchez
  long-range method over the 92 Beets pairs), paralleling the hermaphrodite Ripoll layer. 11,586
  predicted edges; see [`analysis/morillo_male_neuropeptide/`](../../analysis/morillo_male_neuropeptide/).

## Source

Morillo KS, St Ange J, Weng Y, Kaletsky R, Murphy CT. *Single-nucleus neuronal transcriptional
profiling of male* C. elegans *uncovers regulators of sex-specific and sex-shared behaviors.*
**Cell Reports** 2025. PMID 40682776 · PMC12908727 · doi:10.1016/j.celrep.2025.116016.

- **Ligands (Phase A):** `mmc8.xlsx`, sheets *"Herm/Male - Sexshared FlpNlpIns SCT"* —
  SCT-normalized mean expression, **neuron** column × gene row, for the sex-shared FLP/NLP/INS
  ligands.
- **Receptors (Phase B):** `mmc12.xlsx`, sheets *"HermThr1(0.5%)"* / *"MaleThr1(0.5%)"* —
  SCT-normalized mean expression, **cluster** column (row 1 = cluster number, row 2 = annotation) ×
  gene row, genome-wide; we read the NPP-GPCR receptor rows only.
- Neither supplement is **vendored** in this repo (large third-party downloads, treated as untrusted
  data). `build_expression.py` (mmc8) and `build_receptor_expression.py` (mmc12) read them from a
  path given on the command line or via `MORILLO_MMC8` / `MORILLO_MMC12`, run with `python -I`. The
  committed CSVs below are derived from them.

## Binarization cutoff (calibrated against CeNGEN, not arbitrary)

mmc8 holds **continuous** SCT values, so "cell X expresses gene G" needs an explicit cutoff. The
Morillo-herm value is thresholded at **T = 0.2526**, the cutoff that best reproduces (max F1)
**CeNGEN threshold-4** hermaphrodite calls — the same gold standard CIRCE's hermaphrodite
neuropeptide layer already uses.

- **Calibration set:** the 42 neuropeptide-ligand genes shared between `mmc8` and
  `../ripoll-2023-neuropeptide/mechanistic/np_genes.csv`, over the mmc8 columns that map 1:1 to a
  CeNGEN neuron/class (2,730 gene×neuron pairs, 12.2% CeNGEN-positive).
- **Fit:** AUC = **0.907**; best-F1 cutoff T = 0.2526 (precision 0.80, recall 0.64); prevalence
  CeNGEN 12.2% vs Morillo@T 9.7%.
- **Transfer:** the *same* T is applied to the male sheet — male and herm mmc8 share one platform,
  pipeline, and normalization, so T is a property of the assay, calibrated where a gold standard
  exists (herm) and transferred to the sex where none does (male). See the proposal doc for the
  mmc12 cross-check (ligand AUC 0.911 at T≈0.28) and the threshold-semantics caveat.

**Receptors (Phase B)** get their own cutoff — receptors are lower-expressed and noisier. The mmc12
herm value is thresholded at **T = 0.0491**, calibrated the same way over the 45 NPP-GPCRs and the
mmc12 clusters mapping 1:1 to a CeNGEN neuron/class (AUC = **0.834**; precision 0.47, recall 0.66;
CeNGEN prevalence 16.0% vs Morillo@T 22.8%) and transferred to male. The modest precision reflects
snRNA detecting low-level receptor transcripts below CeNGEN's stringent threshold-4 — a caveat for
any **edges** derived from this layer (Phase C), not for the expression records themselves.

**Ionotropic receptors (LGICs) — the male Part C substrate** get their *own* cutoff again (a
different gene class than the NPP-GPCRs; the T=0.0491 above is not transferable). This is the male
counterpart to the hermaphrodite CeNGEN ionotropic layer (`../cengen-ionotropic-receptors/`), built
to carry the Part C predicted chemical-synapse sign into the male (issue #110). The mmc12 herm value
is thresholded at **T = 0.054361**, the **prevalence-matched** cutoff: the value making the
Morillo-herm positive rate equal CeNGEN threshold-4 hermaphrodite prevalence (12.14%) over the 58
ionotropic genes present in mmc12 and the clusters mapping 1:1 to a CeNGEN-profiled CIRCE cell
(AUC = **0.865**; precision = recall = 0.537 at T), then transferred to male.

- **Why prevalence-matched, not max-F1** (which the NPP-GPCR layer used): CIRCE's documented Part C
  limitation is **over-calling broadly-expressed anion channels (GluCls) → excess inhibitory/complex
  sign**. The max-F1 ionotropic cutoff (T=0.0333) over-calls expression (prevalence 17.8% vs 12.1%),
  feeding exactly that failure mode. Prevalence-matching holds the male layer at the *same* detection
  stringency as the hermaphrodite CeNGEN layer — the precondition for comparing the two signed
  connectomes, which is the whole point of building the male layer. Sensitivity: max-F1 T=0.0333 →
  1,953 herm-calibration positives; prevalence-matched T=0.0544 → 1,282 (= CeNGEN exactly).
- **6 of the 64 catalog genes are absent from mmc12** (below its 0.5% gene-inclusion floor):
  `acr-1`, `acr-4`, `acr-13`, `ggr-1`, `ggr-2`, `ggr-3`. The three `ggr` genes are already excluded
  from the sign engine (extrasynaptic / reassigned, PRs #106/#108), so their absence does not affect
  male sign derivation.
- The audited ionotropic catalog (`../cengen-ionotropic-receptors/ionotropic_receptor_genes.csv`) is
  the single source of truth for the gene set + cation/anion mapping; no gene list is re-curated here.

## Neuron reconciliation (mmc8 column label → CIRCE cells)

mmc8 columns mix individual neurons (`HOA`), neuron classes (`AIY`, `CEM`), merged clusters the
snRNA could not resolve (`PHA/PHB/ASH`), serial-homolog groupings (`RnA`, `CP Neurons`, `R5,7,9A`),
and non-neuronal cells (`Intestine`, `Sperm`). Policy (per the proposal's resolved curation choices,
extended with ontology-grounded grouping expansion):

- **Distinct-type merged clusters dropped** — a label naming more than one *different* class
  (`PHA/PHB`, `AVE/AVA`, `CEM/Ray1,5,7B`): a pooled value over distinct cell types, not per-neuron.
- **Non-neuronal / heterogeneous super-groups dropped** (`Intestine`, `Sperm`, `Hypodermis`,
  `Motor Neurons`, `Mechanosensory Neurons`, `Touch Neurons`, `Male N`, …).
- **Serial-homolog groupings EXPANDED** (`morillo_groupings.csv`) — a label that is *one* WBbt class
  or serial homologs of one: rays `RnA` (`WBbt:0006972`) / `RnB` (`WBbt:0006973`) and ray subsets
  (`R5,7,9A`, `Ray1,5,7A/B`), `IL2DV`/`IL2LT` (`WBbt:0005118`), `CP Neurons`/`CP7,8`
  (`WBbt:0005310`), `VC4/5` (`WBbt:0005304`). These expand to their member cells, each record tagged
  **`grouped`** — a *provenance/granularity* marker, **not** a lower confidence: the cells co-cluster
  because their transcriptomes are alike, so the call is as real as a class-level `reported` call, it
  just comes from a multi-class aggregate (coarser spatial resolution). The full per-cell records are
  kept; the tag only lets a strict single-neuron analysis identify/exclude multi-class pools. Unlike
  `PHA/PHB`, these are not distinct-type mergers.
- **Ventral-cord classes aliased** to CIRCE's `-n` class names (`VB`→`VBn`, … `AS`→`ASn`).
- **Male-specific neurons included** where Morillo resolved them individually (`CEM`×4, `HOA`, `HOB`,
  `PHD`×2, `SPC`/`SPD`/`SPV`×2, `CA7`, `CP9`, `PVX`, and **`PVS`** — see below).
- **PVP pair sexual dimorphism.** Audited against WBbt ("called X in hermaphrodite"): the male PVP
  neurons are the distinct male-specific terms **`PVU`** (`WBbt:0007836`, herm `PVPL`) and **`PVS`**
  (`WBbt:0007837`, herm `PVPR`). Cook 2019 reconstructs them under the herm names, so the build
  relabels **male `PVPL`→`PVU`, `PVPR`→`PVS`** (`_MALE_DIMORPHIC_ALIAS`), leaving `PVPL`/`PVPR`
  hermaphrodite-only. `PVS` carries its mmc8 ligand column (`reported`); `PVU` has no Morillo data
  (structural-only). The male `PVP` *receptor* cluster has no WBbt male PVP member and so yields
  nothing in the male (not forced onto PVU/PVS — WBbt's `PVP` does not contain them).
- Everything else kept is an individual cell or a neuron class; the build expands a class label to
  its member cells present in that sex (class-level calls, as with CeNGEN).

## Gene resolution

**Ligands.** `morillo_genes.csv` maps each mmc8 gene symbol to its WormBase gene id (`WB:WBGene…`),
resolved via MyGene.info (species 6239) and **cross-checked against `np_genes.csv` with zero
mismatches** for the 42 overlapping genes. All **133** mmc8 ligands are resolved. Two were not in
MyGene under their Morillo names and were resolved by WormBase curation to their canonical synonyms:
**`nlp-73` = `ctdh-1` (WBGene00013964)** and **`nlp-77` = `srlf-1` (WBGene00015514)**. The gene nodes
keep the Morillo symbol (the source's naming); the WBGene id is the authoritative key.

**Receptors.** `morillo_receptor_genes.csv` is the **45** NPP-GPCRs of the Beets/Ripoll pair set that
are present in mmc12, taken directly from `np_genes.csv` (already authoritative — no external lookup).
Six (`npr-37/39/40/41/42/43`) fall below mmc12's 0.5% gene-inclusion threshold and are absent from
the atlas, so they carry no Morillo receptor expression.

## Files

| File | What |
|------|------|
| `morillo_genes.csv` | symbol → WBGene for the 133 ligands (committed curation artifact) |
| `morillo_herm_expression.csv` / `morillo_male_expression.csv` | `cell,gene_symbol` ligand calls (mmc8) |
| `build_expression.py` | regenerates the ligand CSVs from `mmc8` + `morillo_genes.csv` |
| `morillo_receptor_genes.csv` | symbol → WBGene for the 45 NPP-GPCR receptors present in mmc12 |
| `morillo_herm_receptor_expression.csv` / `morillo_male_receptor_expression.csv` | `cell,gene_symbol` receptor calls (mmc12) |
| `build_receptor_expression.py` | regenerates the receptor CSVs from `mmc12` + `morillo_receptor_genes.csv` |
| `morillo_herm_ionotropic_receptor_expression.csv` / `morillo_male_ionotropic_receptor_expression.csv` | `cell,gene_symbol,wbgene` ionotropic-receptor (LGIC) calls (mmc12) — the Part C male substrate |
| `build_ionotropic_receptor_expression.py` | regenerates the ionotropic CSVs from `mmc12` + the audited ionotropic catalog |
| `calibrate_ionotropic_cutoff.py` | derives the prevalence-matched cutoff T=0.054361 against CeNGEN (reproducibility) |

`cell` is a source column label (individual cell or neuron class, `-n`-aliased); the build expands
classes to member cells per sex. mmc12 is a combined atlas (all 145 clusters appear in every sheet),
so the build skips columns that belong to the other sex (e.g. male-specific `CEM` in the herm sheet).

## Reproduce

```
MORILLO_MMC8=/path/to/mmc8.xlsx   python -I data/morillo-2025-male/build_expression.py
MORILLO_MMC12=/path/to/mmc12.xlsx python -I data/morillo-2025-male/build_receptor_expression.py
MORILLO_MMC12=/path/to/mmc12.xlsx python -I data/morillo-2025-male/build_ionotropic_receptor_expression.py
uv run cckg build
```

Current output — **ligands:** 1,556 herm + 809 male per-cell records (172 / 132 cells);
**receptors:** 1,664 herm + 1,603 male per-cell records (169 / 178 cells; 17 male-specific each);
**ionotropic receptors (LGICs):** 1,253 herm + 1,204 male per-cell records (169 / 167 cells;
48 / 46 genes). The cutoff is reproducible via `calibrate_ionotropic_cutoff.py`.

## Caveats

- **snRNA vs scRNA.** Morillo is single-*nucleus*; CeNGEN is single-*cell*. Male-vs-herm comparisons
  use Morillo's **own** herm sheet (never cross-wired against CeNGEN), so the two Morillo datasets
  are tagged distinctly and never pooled with the CeNGEN-derived layers.
- **Class-level calls.** A class column's call is assigned to every member cell; this is a class-
  level measurement, not a true per-cell one (the same convention as the CeNGEN-derived layers).
- **Binarized from continuous data at a single cutoff;** sex-bias of low-expression peptides is
  threshold-sensitive (see the proposal's threshold-semantics finding).
