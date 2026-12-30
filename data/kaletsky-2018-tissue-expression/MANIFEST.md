# Pinned reference — Kaletsky 2018 adult four-tissue transcriptome

Adult, FACS-sorted, tissue-specific transcriptomes for the four major *C. elegans* somatic tissues
(**neuron, muscle, intestine, hypodermis**). Used as an **independent cross-check** of the curated
body-wall-muscle ionotropic-receptor substrate built for Part D increment 1
([`../muscle-ionotropic-receptors/`](../muscle-ionotropic-receptors/MANIFEST.md)); the cross-check
lives at [`analysis/partd_muscle_substrate_crosscheck/`](../../analysis/partd_muscle_substrate_crosscheck/README.md).

The **muscle** sample is the directly relevant one: it was sorted with **`myo-3::GFP`**, and `myo-3`
(body-wall myosin heavy chain) is a body-wall-muscle marker — so this is an adult **body-wall-muscle**
transcriptome, the same tissue the curated substrate describes.

## Source

- **Paper:** Kaletsky R, Yao V, Williams A, Runnels AM, Tadych A, Zhou S, Troyanskaya OG, Murphy CT.
  *Transcriptome analysis of adult Caenorhabditis elegans cells reveals tissue-specific gene and
  isoform expression.* PLoS Genet 14(8):e1007559, 2018.
- **DOI:** 10.1371/journal.pgen.1007559 · https://doi.org/10.1371/journal.pgen.1007559
- **Raw data:** NCBI BioProject **PRJNA400796** (no GEO accession is given for this paper's own data).
- **Downloaded (UTC):** 2026-12-29, from the PLoS article's Supporting Information
  (`https://journals.plos.org/plosgenetics/article/file?type=supplementary&id=10.1371/journal.pgen.1007559.sNNN`).
- **Lab:** Murphy / Troyanskaya (Princeton). Method: adult cells dissociated and FACS-sorted on
  tissue-specific GFP reporters (muscle `myo-3`, neuron `unc-119`/`rab-3`, intestine `elt-2`,
  hypodermis `dpy-7`), then bulk RNA-seq per tissue.

## Files (verbatim PLoS captions)

| File | PLoS id | Caption | Used for |
|------|---------|---------|----------|
| `S1_Table_expressed_genes.xlsx` | s010 | "Expressed genes." — per-tissue lists; genes called expressed at a detection threshold of **≥1 count per million in ≥5 samples**. Sheets: `hypodermis`, `intestine`, `muscle`, `neurons`, `ubiquitous`. | **Presence call** (headline). The `muscle` sheet (7,690 genes; fully contains the 5,359-gene `ubiquitous` set) is the "expressed in muscle" universe. |
| `S8_Table_tissue_enriched.xlsx` | s017 | "Tissue-enriched genes." — genes highly expressed (**logRPKM > 5**) and significantly DE vs the average across the other tissues (**FDR ≤ 0.05, logFC > 2**; edgeR). Sheets: `hypodermis`, `intestine`, `muscle`, `neurons`. | **Specificity floor** (reported, not headline). Muscle-enriched = 426 genes; receptors are not expected to clear this bar. |

Both tables carry a `WormBase Gene ID` column (`WBGene…`), so they join directly to the audited
ionotropic catalog (`../cengen-ionotropic-receptors/ionotropic_receptor_genes.csv`, keyed on WBGene).

## Scope / caveats

- **Expressed ≠ enriched.** For a *receptor-presence* question the detection call (S1) is the right
  binarization; the enriched call (S8) is a stringent specificity filter under which moderately
  expressed receptors (including the curated body-wall-muscle receptors) do not appear. The
  cross-check uses S1 as the headline and reports S8 alongside.
- **Bulk, FACS-sorted.** A low-CPM detection can reflect genuine low-level muscle expression *or*
  sort contamination / ambient RNA from other tissues; the ≥1-CPM threshold is permissive. This is
  exactly why the cross-check treats atlas-only receptor calls (e.g. the glutamate-gated chlorides)
  as *candidates to revisit*, not as corrections to the curated set.
- **Body-wall muscle only.** `myo-3` does not mark pharyngeal, vulval/uterine, or enteric muscle, so
  this sample speaks only to the body-wall-muscle substrate (the scope of Part D increment 1).
- Only the two muscle-relevant supplementary tables are vendored; the paper's other 20 supplementary
  files (figures, GO terms, splicing, human-ortholog comparisons) are not needed here.

## Reproduce the cross-check

```
uv run cckg build          # (re)generate outputs/connectome.json, needed for the real-edge impact
uv run python -I analysis/partd_muscle_substrate_crosscheck/crosscheck.py
```
