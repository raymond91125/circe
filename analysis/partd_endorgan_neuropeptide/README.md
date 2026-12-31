# A predicted end-organ ⇄ neuron neuropeptide connectome (Part D, D2)

The predicted "wireless" neuropeptide network of the *C. elegans* hermaphrodite, extended beyond the
nervous system to its **end organs** — intestine, gonad, egg-laying apparatus, rectum, coelomocytes,
GLR cells, and the head mesodermal cell. These are the non-neuronal tissues that *receive* and *send*
neuropeptides, closing the humoral loop that a neuron-only connectome cannot represent. It ships as a
pair of KG datasets (`connection_type = neuropeptidergic`, `sex = hermaphrodite`):

| dataset | cutoff | end-organ edges |
|---|---|---|
| `circe_derived_neuropeptide_endorgan_lr_p2` | ≥2 % of cells (permissive) | **1,281** |
| `circe_derived_neuropeptide_endorgan_lr_p5` | ≥5 % of cells (CeNGEN-calibrated) | **557** |

The binarised end-organ expression substrate is its own dataset,
`ghaddar_2023_endorgan_expression` (28 GeneExpression records over the 7 tissues). Regenerate the
numbers below with `uv run python analysis/partd_endorgan_neuropeptide/summarize.py` (reads
`outputs/connectome.json` → `results.json`; deterministic, pure set logic).

## Method — the *same* validated engine, a new substrate

A directed edge *source → target* exists when, for one of the 92 biochemically deorphanized NPP–GPCR
pairs (Beets et al. 2023, EC50 ≤ 500 nM), the **source expresses the ligand** and the **target
expresses the cognate GPCR**; the edge weight is the number of such pairs. No anatomical gating — the
Ripoll-Sánchez **long-range** (LR) diffusion model. This is the identical `derive_neuropeptide_edges`
engine that reproduces Ripoll's 53,558-edge hermaphrodite LR network *exactly* and that derived the
male network (`analysis/morillo_male_neuropeptide/`).

Only the substrate is extended:

* **Neurons — unchanged.** CeNGEN threshold-4 calls (`np_gene_expression.csv`). The neuron↔neuron
  sub-block of the combined derivation is byte-for-byte Ripoll's published LR network (verified in
  `tests/test_sex_build.py::test_endorgan_neuropeptide_connectome`), so **only end-organ-involving
  edges are minted here** — neuron↔neuron stays in the Ripoll datasets, never duplicated.
* **End organs — Ghaddar et al. 2023 whole-body atlas.** The young-adult hermaphrodite single-cell
  atlas (`data/ghaddar-2023-whole-body/`, Zenodo 7957281), pooled from its 180 fine cell types to
  **WBbt-grounded tissue groups**, binarised at a percent-of-cells-expressing cutoff (atlas authors'
  `count ≥ 1` definition). The pharyngeal neuron `M4` — which the atlas mis-bins under *Pharynx* — is
  excluded (it is already a CeNGEN neuron).

### The seven end-organ tissue nodes

| atlas tissue group | CIRCE cell | WBbt | node |
|---|---|---|---|
| Intestine | `int` | WBbt:0005772 | reused |
| Head mesodermal cell | `HMC` | WBbt:0004697 | reused |
| Egg-laying apparatus | `egg_laying_apparatus` | WBbt:0008587 | minted |
| Rectum | `rectum` | WBbt:0005773 | minted |
| GLR cells | `GLR` | WBbt:0005176 | minted |
| Coelomocytes | `coelomocyte` | WBbt:0005751 | minted |
| Somatic gonad | `somatic_gonad` | WBbt:0005785 | minted |

These are the curated, cleanly-groundable tissues that participate in the predicted network. Tissue
groups that express no pair-relevant gene (and heterogeneous grab-bags like *Support cells* that do
not ground to one anatomical term) are not admitted — the substrate is deliberately bounded to the
nodes the KG can defend.

## What the network says

**End-organ → neuron dominates** (966 of 1,281 edges at 2 %; 524 of 557 at 5 %). The end organs are
overwhelmingly *ligand sources* broadcasting to the nervous system — the humoral afferent arm — far
more than they are GPCR-bearing targets. That direction is the biologically expected one: the
intestine, gonad and egg-laying apparatus are major peptide-secreting tissues, and the positive
control bears this out — the intestine's top ligand is **nlp-40**, the NLP-40→AEX-2 defecation-motor
signal, recovered without being sought.

Participating tissues (2 % cutoff): sources = egg-laying apparatus (213), rectum (169), GLR (156),
HMC (156), coelomocytes (156), somatic gonad (103), intestine (18); targets = egg-laying apparatus
(269), coelomocytes (37), rectum (9).

## Sensitivity — the two cutoffs as a pair

The two cutoffs bracket the binarization choice; raising it from 2 % to 5 % can only *remove*
expression, so the networks are strictly nested:

| | 2 % | 5 % |
|---|---|---|
| edges | 1,281 | 557 |
| end-organ → neuron | 966 | 524 |
| neuron → end-organ | 310 | 33 |
| end-organ ↔ end-organ | 5 | 0 |
| end-organ sources / targets | 7 / 3 | 5 / 1 |
| max edge weight | 13 | 4 |

`summarize.py` asserts the nesting directly: **5 % ⊆ 2 %** (edge set), and every surviving edge's
weight at 5 % is **≤** its weight at 2 % (fewer pairs active) — never greater. 724 of the 2 % edges
drop at 5 %. The **direction and headline survive both cutoffs**: end-organ→neuron is the dominant
mode at either threshold (75 % of edges at 2 %, 94 % at 5 %), and the egg-laying apparatus,
coelomocytes, GLR and HMC remain the principal hubs. What does *not* survive is the long tail of
low-abundance signalling (the neuron→end-organ arm collapses 310→33), so claims about *weak*
end-organ GPCR expression are cutoff-dependent and are not made here.

## What this does **not** claim — calibration

* **Predicted, not observed.** Like the Ripoll and male networks, every edge is a biochemical
  *potential*: co-expression of a cognate ligand/receptor pair, not a measured signalling event.
* **A conservative lower bound.** The atlas is shallower than CeNGEN; a discrepancy check (atlas
  `≥1` vs CIRCE's CeNGEN neuron calls, ~9,300 pairs) found 98 % specificity but that ~30 % of
  CIRCE-positive calls fall below 1 % in the atlas — overwhelmingly low-abundance GPCRs (*aex-2*,
  *ckr-1*). The end-organ substrate therefore *under*-calls; real end-organ connectivity is at least
  this dense. This is why neurons keep CeNGEN rather than being re-derived from the atlas.
* **Pooling dilutes subtype signals.** Tissue-group resolution pools every cell of a tissue into one
  percent-cells figure, so a peptide expressed strongly in a rare sub-population of (say) the somatic
  gonad can fall below cutoff and vanish. The tissue-group choice buys full WBbt grounding and
  statistical robustness at the cost of sub-tissue detail — a fine-cell-type increment is left as
  future work.
* **Long-range only, hermaphrodite only, NPP–GPCR only.** No short/mid-range anatomical gating; and
  insulin→DAF-2 is out of scope (DAF-2 is a receptor tyrosine kinase, not a GPCR — see the Part D
  proposal). The aminergic sibling layer is D2c below.

## D2c — monoamine end-organ targets

The monoamine counterpart, shipped as a second sensitivity pair:

| dataset | cutoff | edges |
|---|---|---|
| `circe_derived_monoamine_endorgan_p2` | ≥2 % cells | **10** |
| `circe_derived_monoamine_endorgan_p5` | ≥5 % cells | **2** |

Substrate: `ghaddar_2023_endorgan_monoamine_expression` (the end-organ monoamine-GPCR calls).

**Asymmetric by construction.** Monoamine *production* is neuron-restricted (the 19 canonical
aminergic neurons), so end organs are **targets only** — every edge is neuron → end organ. A directed
edge exists when the source neuron produces a monoamine (serotonin / dopamine / octopamine / tyramine)
and the end organ expresses a cognate GPCR for one of the 14 Bentley et al. 2016 pairs; weight = the
number of such receptors. The producer→monoamine attribution is the *validated* decomposition behind
CIRCE's published monoamine connectome (`data/ripoll-2023-monoamine/mechanistic/`), and the receptor
side is the Ghaddar atlas at the same 2 %/5 % cutoffs and tissue nodes as the NP layer.

**The network is deliberately thin** — and that sparsity is the finding. Only two end organs clear the
cutoff: **GLR cells** express `dop-2` (a dopamine GPCR, 3.7 % of cells) and the **egg-laying apparatus**
expresses `ser-3` (an octopamine GPCR, 6.0 %). So at 2 % the 8 dopaminergic neurons each reach GLR (8
edges) and the 2 octopaminergic neurons each reach the egg-laying apparatus (2 edges); at 5 % only the
egg-laying apparatus survives (2 edges). The octopamine→egg-laying axis is well-established biology
(octopamine suppresses egg-laying), a reassuring positive control. The thinness is exactly what the
proposal anticipated: monoamine GPCRs are overwhelmingly **neuronal**, so at the atlas's depth and
tissue-group resolution very little metabotropic monoamine reception surfaces in end organs. This is a
conservative lower bound, not a claim that end organs are weakly aminergically modulated — the
ionotropic amine-gated channels and sub-threshold GPCRs are not captured here.

## Prior art

The source atlas publication (Ghaddar et al. 2023) performed a continuous cell-to-cell ligand–
receptor analysis (CPM-log1p expression + permutation p-values), not a hard-binarised connectome, and
did not restrict to the Beets deorphanized NPP–GPCR set or reconcile against the Ripoll LR network.
CIRCE's contribution is to run the *same* validated binary LR engine that reproduces Ripoll exactly,
over this atlas's tissue substrate, so the end-organ edges are directly comparable to — and nest
cleanly with — the neuron-only network already in the graph.
