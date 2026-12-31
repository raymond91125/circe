# Ghaddar et al. 2023 — whole-body adult atlas (Part D, D2 non-neuronal substrate)

Per-cell-type NPP/GPCR expression from the adult *C. elegans* whole-body single-cell atlas — the
**non-neuronal expression substrate** for Part D's **D2** (neuroendocrine end-organ ⇄ neuron
connectome). Issue #116 (Part D); proposal `docs/proposals/part-d-end-organ-signaling.md` §D2.

## Source

Ghaddar A, Armingol E, Huynh C, Gevirtzman L, Lewis NE, Waterston R, O'Rourke EJ (2023).
**Whole-body gene expression atlas of an adult metazoan.** *Science Advances* 9(25):eadg0506.
doi:10.1126/sciadv.adg0506 · PMID 37352352 · PMC10289653.

Wild-type **young-adult hermaphrodite** (N2, 20 °C), decontaminated scRNA-seq, 154,251 QC-passing
cells, **180 annotated cell types** in 18 tissue groups.

## Vendored artifact (committed)

`npp_gpcr_celltype_expression.csv` — 20,520 rows = 180 cell types × 114 target genes.
Columns: `assigned_cell_type, cell_type_group, wbgene, gene_symbol, category, n_cells, n_expressing`.
`n_expressing` is the number of cells of that type with **(decontaminated) count ≥ 1** — the atlas
authors' own "expressed" definition (notebook `004-create_scaled_TPM_and_percent_cells_expressed`:
`rowSums(exprs >= 1) / ncol(exprs) * 100`). Percent-cells = `n_expressing / n_cells`; the CIRCE
build computes that and binarises it.

The **114 target genes** are CIRCE's own NPP/GPCR set, keyed by WBGene (the atlas `.var` is
WBGene-indexed → exact join, 0 genes missing): 49 NPP ligands + 51 NP GPCRs
(`../ripoll-2023-neuropeptide/mechanistic/np_genes.csv`) + 14 monoamine receptors
(`../ripoll-2023-monoamine/mechanistic/monoamine_receptor_genes.csv`).

## Not committed (large source) — pinned download

The atlas object is **not** committed (1.88 GB). Download from Zenodo and re-run the extractor:

- **Zenodo DOI 10.5281/zenodo.7957281**, file `cds_baseline_post_sub.h5ad`
  (AnnData / HDF5; `.obs.assigned_cell_type` = 180 types, `.obs.cell_type_group` = 18 groups,
  `.var` WBGene-indexed, `.X` = decontaminated expression).
  - size 1,878,567,987 bytes · **md5 `e0e0dcd85cc9b8e7afc6a36221f3c727`**
  - `curl -L --retry 5 --retry-delay 20 --retry-all-errors \
     "https://zenodo.org/records/7957281/files/cds_baseline_post_sub.h5ad?download=1" \
     -o cds_baseline_post_sub.h5ad`  (Zenodo rate-limits large downloads → the retry flags).

GEO GSE226715 hosts only the raw per-sample matrices (no cell-type annotation) and is **not** usable
for this substrate.

## Reproduce the committed CSV

```
uv run --with anndata --with scipy python \
  data/ghaddar-2023-whole-body/extract_npp_gpcr_celltype_expression.py \
  /path/to/cds_baseline_post_sub.h5ad
```

`extract_npp_gpcr_celltype_expression.py` is committed and deterministic (sorted output, no network).
`anndata` is not a CIRCE dependency — it is pulled in ephemerally for this one-time step only; the
committed CSV is what the build consumes.

## How the build uses it (D2)

The build (`src/celegans_connectome_kg/build/assemble.py`) aggregates the 180 fine types to the
**14 non-neuronal tissue groups** (pooling all cells of a group → percent-cells), binarises at two
cutoffs, and runs the existing `derive_neuropeptide_edges` engine (neurons keep CeNGEN unchanged, so
the neuron↔neuron sub-block reproduces Ripoll's published 53,558-edge long-range network exactly):

- **Tissue groups (14):** Body wall muscle, Coelomocytes, Egg-laying apparatus, Excretory, GLR cells,
  Germline, Head mesodermal cell, Hypodermis, Intestine, Pharynx, Rectum, Seam, Somatic gonad,
  Support cells. (Groups `Neurons`, `Unassigned`, `Atypical cells`, `Embryonic` are excluded; the
  single pharyngeal **neuron M4**, which the atlas bins under `Pharynx`, is also excluded — it is
  already a CeNGEN neuron.)
- **Cutoffs (sibling datasets, a sensitivity pair):** `≥2%` (permissive, maximises recovery) and
  `≥5%` of cells (CeNGEN-calibrated — the cutoff best reproducing CeNGEN threshold-4 neuron calls;
  see `analysis/partd_endorgan_neuropeptide/`).

**Caveat (documented):** pooling to tissue groups dilutes expression that is specific to a constituent
cell subtype (e.g. the intestinal `nlp-40` signal, strong in a sub-population, falls below ≥5% when
pooled over all intestine cells). This is the deliberate cost of the reliable-tissue-call resolution;
a future fine-cell-type increment can recover it. The resulting end-organ network is a conservative
lower bound.
