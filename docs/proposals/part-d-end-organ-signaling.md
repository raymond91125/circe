# Proposal: Part D — end-organ signaling (neuron ⇄ muscle, intestine, hypodermis, …)

*Status: proposal / scoping (no schema or data changes yet). Drafted 2026-12-23. Follows the
structure of the [contactome / signed-functional](contactome-and-signed-functional.md) and
[Morillo male](morillo-2025-male-expression.md) proposals.*

Enrichments to CIRCE's **signaling layers** so that *end organs* — body-wall and other muscle,
intestine, hypodermis/epidermis, glands, gonad, coelomocytes — become first-class participants in
the graph, both as **targets** of neuronal output and as **sources** of signals back to neurons.
Scoped together because all three share one dependency: a **non-neuronal expression substrate**,
which is the actual void. The derivation engines already exist.

- **D1 — Wired neuron→muscle synapse sign (extend Part C):** assign a predicted excitatory/
  inhibitory **sign** to the neuromuscular-junction (NMJ) chemical synapses Cook already carries,
  by adding a *muscle* ionotropic-receptor expression substrate and running the **existing**
  `synapse_sign.py` engine. *(PROPOSED — highest leverage, self-validating; see D1.)*
- **D2 — Neuroendocrine end-organ ⇄ neuron connectome (reuse the NPP×GPCR engine, new substrate):**
  derive end-organ ⇄ neuron **neuropeptide** edges by feeding the *existing* cell-agnostic
  `derive_neuropeptide_edges` engine a whole-body expression substrate (end organs + neurons) × the
  92 Beets 2023 pairs — the same move that already produced CIRCE's derived male NP connectome.
  Captures the dominant (secreted, non-synaptic) FLP/NLP → GPCR axis; long-range only. *(SCOPED — see
  D2. Note: the insulin→DAF-2 / TGF-β axes are RTK-mediated, outside NPP×GPCR → curated in D3.)*
- **D3 — Curated non-GPCR & sensory afferent edges:** a small literature-curated edge set for
  signaling that is not NPP×GPCR-derivable — the **RTK/TGF-β endocrine axes** (intestinal insulin-like
  peptides → neuronal DAF-2; DAF-7 → DAF-1/DAF-4) and mechanosensory/stress feedback (muscle stretch →
  DVA via TRP-4; hypodermal/intestinal → neuron stress). *(PROPOSED — see D3.)*

**The single real gap is the substrate.** CeNGEN (Part C) and Morillo (male) are neuron-only, so the
instant an end organ appears as a target the derivation goes dark (Part C already measured this:
~93 % of "unpredicted" chemical synapses are onto cells CeNGEN never profiled, overwhelmingly body-
wall muscle). Fill the non-neuronal substrate and the existing engines light up end-organ signaling
with no new derivation code. **Schema impact: expected minimal** — end organs are already `Cell`s
with `cell_type ∈ {muscle, other}`, WBbt-grounded; `GeneExpression`, `Connection.sign`, and the
`predicted_sign` / neuropeptide / monoamine machinery are all reused.

---

## Prior art — non-neuronal expression substrates (checked 2026-12-23)

The load-bearing decision is which atlas supplies non-neuronal receptor/ligand expression. Ranked
for this use (adult stage to match Cook; coverage of the end organs in question; whether ligand–
receptor inference already exists as a comparator):

| Dataset | Stage / platform | Coverage | Fit |
|---|---|---|---|
| **Whole-body adult atlas** — *Whole-body gene expression atlas of an adult metazoan* (Ghaddar et al.), Sci Adv 2023, [`10.1126/sciadv.adg0506`](https://www.science.org/doi/10.1126/sciadv.adg0506) | **Young-adult hermaphrodite** scRNA-seq (N2) | **180 cell types** (175 adult-herm after removing L4/male/embryo), 19,657 genes, all tissues (intestine, hypodermis, body-wall + non-striated muscle, …) | **Primary.** Adult (matches Cook); **infers body-wide ligand–receptor cell-cell communication** (cell2cell / Tensor-cell2cell). Data: **GEO GSE226715** (processed single-cell **RDS** object), raw **PRJNA941276**; browser **wormseq.org**. See the D2 availability note for the processing caveats. |
| **Kaletsky 4-tissue atlas** — PLoS Genet 2018, [`PMC6105014`](https://pmc.ncbi.nlm.nih.gov/articles/PMC6105014); 2019 aging extension adds coelomocytes | Adult, FACS tissue-sorted bulk | neuron / intestine / hypodermis / muscle (+coelomocyte) | **Cleanest to binarize** (bulk, few tissues, tissue-enriched gene calls). Best for D1 muscle substrate; coarse (no single-cell). |
| **Cao 2017 sci-RNA-seq** — Science 2017, [atlas](https://atlas.gs.washington.edu/worm-rna) | **L2 larva**, sci-RNA-seq (~50k cells) | ~27 types incl. non-neuronal | Finer single cells but **larval** (stage mismatch vs adult Cook); reach cell types the others miss. |
| **Aging cell atlas** — Meng Wang lab, Cell Reports 2023 ([`S2211-1247(23)00913-0`](https://www.cell.com/cell-reports/fulltext/S2211-1247(23)00913-0)); [`mengwanglab.org/atlas`](https://mengwanglab.org/atlas) | Adult + age series, snRNA-seq | ~211 cell groups, all tissues | Adds an **age axis**; snRNA caveat (cf. Morillo). Secondary / sensitivity substrate. |
| Packer 2019 embryo lineage atlas (Science 2019) | Embryo | 284 lineage-resolved types | Developmental only — out of scope for adult signaling. |

**2025–2026 watch-list (noted, not load-bearing):** a 2025 juvenile **L1 whole-nervous-system**
atlas preprint (bioRxiv [`2025.11.21.689793`](https://www.biorxiv.org/content/10.1101/2025.11.21.689793v3.full),
neuron-side, extends CeNGEN to L1) and a 2026 **embryonic-intestine** single-cell preprint (bioRxiv
`2026.05.20.726538`). Both too narrow/early to anchor the substrate; revisit if either reaches a
published adult/whole-tissue scope.

**Ligand–receptor maps (already in CIRCE or verified):**
- **Wired (D1):** CIRCE's own audited ionotropic-receptor catalog (Part C, `data/cengen-ionotropic-
  receptors/`) — the NT→cation/anion family map; reused unchanged.
- **Neuroendocrine (D2):** **Beets et al. 2023**, *Cell Reports* ([`PMC7615250`](https://pmc.ncbi.nlm.nih.gov/articles/PMC7615250)) —
  system-wide peptide–GPCR deorphanization, ~461 cognate pairs; the **same** backbone the existing
  Ripoll-Sánchez neuropeptide layer uses. Monoamine GPCR assignments reuse the existing monoamine layer.

---

## D1 — Wired neuron→muscle synapse sign (extend Part C)

> **Status: IMPLEMENTED (increment 1, hermaphrodite body-wall muscle).** Curated BWM substrate
> `data/muscle-ionotropic-receptors/`; new provenance dataset `fenyves_derived_synapse_sign_muscle`;
> engine reused unchanged. **1,768 excitatory / 296 inhibitory / 0 complex / 572 unpredicted** over
> all hermaphrodite NMJs (on `cook_2019_hermaphrodite`: the 1,000 formerly-`unpredicted` muscle NMJs
> become 739 excitatory / 145 inhibitory / 116 unpredicted). Reproduces the textbook reciprocal
> innervation (cholinergic → excitatory, GABAergic → inhibitory, glutamatergic → unpredicted); see
> `analysis/partc_sign_validation/README.md` Result 8.
>
> **Atlas-derived cross-check — DONE.** The curated substrate is independently corroborated against
> Kaletsky 2018 `myo-3`-sorted adult body-wall muscle
> (`analysis/partd_muscle_substrate_crosscheck/`): **6/6** curated receptors detected as expressed in
> muscle, and signing every BWM NMJ with an atlas-derived substrate reproduces the curated sign on
> **95.7 %** of NMJs (100 % of cholinergic + GABAergic edges). The only divergence is the
> deliberately-omitted glutamate layer — the atlas detects glutamate-gated chlorides
> (`avr-14`/`glc-2`/`glc-4`) at a permissive ≥1-CPM call, which would sign ~4 % of BWM NMJs
> (18 glutamatergic pre-neurons) inhibitory; left `unpredicted` pending literature/physiological
> adjudication (watch-list, **adjudicated below — HOLD CONFIRMED**).
>
> **Glutamate hold — literature adjudication (2026-12-31). CONCLUSION: stay `unpredicted`; do NOT
> curate a BWM glutamate layer, not even the narrow IL1 subset.** The atlas GluCl signal is the only
> evidence pointing to glutamatergic inhibition of body-wall muscle, and a targeted literature check
> finds no independent expression or physiological support for it:
>
> - **The 18 glutamatergic pre-neurons onto BWM** (`cook_2019_hermaphrodite`, 41 NMJs) split into
>   15 glutamate-only (33 NMJs: `unpredicted`→inhibitory under the atlas call) and 3 ACh+glutamate
>   co-transmitters (DVA, PVNL, PVNR; 8 NMJs: excitatory→`complex`). The glutamate-only group is
>   dominated by **IL1** (6 cells, 22 of 33 NMJs: IL1L/R, IL1DL/DR, IL1VL/VR); the rest are scattered
>   singletons (AIZL, DVC, OLQDL, PVQL, PVR, RIAR, RIML/RIMR, URYDR).
> - **No GluCl subunit has confirmed BWM expression.** Each of the three atlas-detected genes has an
>   established home that is *not* body-wall muscle: `avr-14` (GluClα3) = extrapharyngeal **neurons**
>   only (ring/ventral-cord motor + mechanosensory ALM/PLM/PVD); `glc-2` (GluClβ) = **pharyngeal pm4**
>   only; `glc-4` = **broadly/ubiquitously** expressed (it entered our call through the *ubiquitous*
>   expression sheet, not the muscle-specific one, so its detection is not muscle-specific evidence).
>   The one subunit any review places in body-wall muscle — `glc-1` — is exactly the one the `myo-3`
>   sort did **not** detect. So the ≥1-CPM BWM signal is best read as low-level/ubiquitous bulk
>   transcript, not a functional muscle channel.
> - **Physiology argues against it.** The canonical inhibitory transmitter at body-wall muscle is
>   **GABA (`unc-49`)**, not glutamate. In the head specifically, IL1 is glutamatergic but its
>   characterized action is on **RMD motor neurons via GLR-1** (a cation/excitatory iGluR) in the
>   head-withdrawal reflex — not a glutamate→GluCl inhibitory synapse onto muscle — and whether IL1
>   synapses are even excitatory or inhibitory is an explicitly open question in the literature.
> - **What would actually unblock it:** a single-cell (not bulk `myo-3`-sorted) BWM transcriptome
>   resolving a GluCl subunit in body-wall muscle, *plus* electrophysiology of a glutamate-evoked
>   Cl⁻ current in body-wall muscle. Neither exists today.
> - Refs: WormBook *Ionotropic glutamate receptors* (NBK19788); nematode ion-channel review
>   (PMC8841521); *C. elegans II* ch. *Mechanosensory control of locomotion* (NBK20005); Royal Soc.
>   head-somatotropy/IL1 review (Phil Trans R Soc B 373:20170367); WormAtlas RMD. (Analysis:
>   `analysis/partd_muscle_substrate_crosscheck/`, `connectome_impact.differing_glutamatergic_pre_neurons`.)
>
> **Male muscle NMJ sign — DONE.** The same sex-neutral curated substrate applied to the male
> connectome (new dataset `fenyves_derived_synapse_sign_muscle_male`): **713 excitatory / 127
> inhibitory / 14 complex / 229 unpredicted**. The male neuron pass now excludes muscle posts too, so
> the male neuron layer's `unpredicted` dropped 3,499 → 2,416 (Result 7), mirroring the hermaphrodite
> relocation. The 14 `complex` are male GABA-co-transmission (Wang dimorphic) onto body-wall muscle —
> a real male signal.
>
> **Pharyngeal + enteric muscle NMJ sign — DONE.** Extended the curated muscle substrate (both sexes)
> to the two other muscle classes with a textbook ionotropic complement: pharyngeal pm4/pm5 (`eat-2`
> nicotinic + `avr-15`/`glc-2` GluCl → M3 glutamatergic **inhibitory**, cholinergic **excitatory**,
> ACh+Glu **complex**) and enteric/defecation muscle (`exp-1`/`lgc-35` GABA-gated **cation** → DVB
> GABA **excitatory**, the textbook exception). Same engine, same `fenyves_derived_synapse_sign_muscle`
> dataset (now 109 muscle cells). Herm muscle tally 1,819 exc / 347 inh / 2 complex / 468 unpred; male
> 734 / 147 / 16 / 186. Reproduces M3→pm4/pm5 inhibition, MC/M-neuron→pm excitation, and DVB→enteric
> excitation (spot-checked). Remaining follow-on: the **uncurated muscle** (other pharyngeal cells
> pm1/2/3/6/7, vulval/uterine `vm*`, male-specific sex muscles) — no textbook complement, stay
> `unpredicted`.

### Why (biological significance)

Part C predicts chemical-synapse sign for neuron→neuron synapses but leaves every **NMJ** unpredicted,
because the postsynaptic muscle has no receptor-expression substrate. Yet NMJs are the connectome's
principal *output* and the best-characterized signed synapses in the animal: classic excitatory
cholinergic (nAChR) and inhibitory GABAergic (`unc-49`) body-wall drive. Part C's own validation
showed this is the single biggest coverage hole (≈93 % of unpredicted synapses are onto unmeasured
cells, mostly muscle).

### Feasibility

- **Substrate:** build a `muscle` ionotropic-receptor expression layer in the Part C CeNGEN-layer
  format (`cell,gene_symbol,wbgene`) from the Kaletsky muscle tissue (or Sci Adv whole-body muscle
  clusters), binarized with a calibrated cutoff — exactly the Morillo male-layer pattern.
- **Engine:** unchanged `synapse_sign.py`; muscle NMJ signs land on a new provenance dataset (e.g.
  `fenyves_derived_synapse_sign_muscle`) parallel to the herm/male sign datasets.
- **Validation we uniquely have here:** the muscle receptor set is small and textbook (nAChR
  `unc-29`/`unc-38`/`lev-1`/`acr-16`; GABA `unc-49`; …), so a derived substrate can be checked
  against curated WormAtlas / primary-literature truth — a ground-truth luxury the male-neuron layer
  lacked. This makes D1 the natural **method-validation** increment for the whole of Part D.

---

## D2 — Neuroendocrine end-organ ⇄ neuron connectome

> **Status: D2a + D2b + D2c IMPLEMENTED (2026-12-30).** The dominant end-organ ↔ neuron axis. Reuses
> the **existing** neuropeptide + monoamine derivation shapes with a whole-body expression substrate.
>
> **D2c — DONE.** The monoamine counterpart: the 19 aminergic neurons → end organs expressing a cognate
> monoamine GPCR (asymmetric, target-only — monoamine production is neuron-restricted), reusing the 14
> Bentley pairs + the validated producer→monoamine attribution. Shipped as a sensitivity pair
> (`circe_derived_monoamine_endorgan_p2`, 10 edges / `_p5`, 2 edges) + substrate
> `ghaddar_2023_endorgan_monoamine_expression`. Deliberately thin (only GLR cells `dop-2` + egg-laying
> apparatus `ser-3` clear the cutoff) — monoamine GPCRs are overwhelmingly neuronal; a lower bound.
>
> **D2a + D2b — DONE.** The Ghaddar et al. 2023 whole-body atlas (`data/ghaddar-2023-whole-body/`,
> Zenodo 7957281) is vendored as a per-cell-type NPP/GPCR expression table and aggregated in-build to
> seven WBbt-grounded end-organ tissue groups (`ingest/ghaddar_atlas.py`). The same
> `derive_neuropeptide_edges` engine, over CeNGEN neurons (unchanged) + the atlas substrate, yields
> the predicted end-organ ⇄ neuron long-range NP connectome, shipped as a **sensitivity pair** of KG
> datasets at percent-cells cutoffs 2 % (`circe_derived_neuropeptide_endorgan_lr_p2`, 1,281 edges) and
> 5 % (`_p5`, 557 edges), plus the binarised substrate as `ghaddar_2023_endorgan_expression`. The
> neuron↔neuron sub-block reproduces Ripoll's 53,558-edge LR network exactly (self-check in
> `tests/test_sex_build.py`), so only end-organ-involving edges are minted. End-organ→neuron is the
> dominant mode (966/1,281 at 2 %). Writeup + numbers: `analysis/partd_endorgan_neuropeptide/`.

### Why (biological significance)

Most end-organ ↔ neuron signaling is **secreted, not wired**: the intestine is a major endocrine
organ, the hypodermis signals in molting and metabolism, and neurons signal back to all of them via
neuropeptides and monoamines. None of this is a synapse, so it belongs in CIRCE's **predicted
extrasynaptic** layers, not the connectome — and those layers are currently **neuron-only** (the
published Ripoll-Sánchez networks are 302×302 neurons; they structurally cannot carry an end organ).

### The engine already exists, and is cell-agnostic (the key enabler)

`derive_neuropeptide_edges` (`ingest/neuropeptide.py`) is the Ripoll long-range construction:
`edge(s→t) for pair (NPP, GPCR) iff s expresses the NPP ligand and t expresses the cognate GPCR`,
weight = number of such pairs, no anatomical gating. Its inputs are plain **gene→set-of-cells** maps
— **nothing in it assumes a cell is a neuron.** Two facts make this load-bearing for D2:

1. It reproduces Ripoll's published **53,558-edge** hermaphrodite long-range network **exactly** from
   CIRCE's own Ripoll expression (per-edge weights identical) — a built-in self-check.
2. It is **already applied to a non-CeNGEN substrate**: `morillo_2025_male_neuropeptide_lr` is the
   first-ever *male* NP connectome, derived in-build from the Morillo male atlas × the 92 Beets pairs,
   with **no vendored matrix** (`assemble.py` ~L1350).

So D2's neuropeptide half is the **same move as the male connectome** — feed the engine a *different
expression substrate* (now whole-body, neurons + end organs) → get a new derived network that
includes end-organ ⇄ neuron edges. No new derivation code; a new substrate + a new derived dataset
wired exactly like the male-NP block.

### Three honest scope corrections (vs the original sketch)

- **Long-range only.** The engine *is* the expression-only (long-range) model. Ripoll's **short/mid**
  range models add the authors' spatial diffusion/anatomical constraint, which CIRCE does not have, so
  end-organ edges can only be derived at the long-range (unconstrained diffusion upper-bound) level.
  A contactome-gated (Part A) short-range variant is a possible stretch goal, not the baseline.
- **The insulin → DAF-2 axis is _out_ of this engine.** DAF-2 is a receptor **tyrosine kinase**, not a
  GPCR; the Beets map is peptide→GPCR only, and `npp_gpcr_pairs.csv` has **zero** `ins-*`/`daf-28`
  rows (checked). The intestinal insulin-like-peptide endocrine axis therefore is **not** NPP×GPCR-
  derivable — it needs a small **curated RTK/TGF-β ligand–receptor set** (insulin→DAF-2, DAF-7→DAF-1/
  DAF-4), which belongs with **D3**'s curated edges, not here. What D2 *does* derive: FLP/NLP
  peptide → GPCR edges wherever an end organ expresses an FLP/NLP ligand or a cognate GPCR.
- **Monoamine half is asymmetric and lower-priority.** Monoamine *production* is essentially
  neuron-restricted (the 19 canonical aminergic neurons); end organs are overwhelmingly *targets*
  (GPCR-expressing), not sources. And CIRCE has **no** monoamine production-derivation engine — only
  `mechanistic/reconstruct.py`, which *validates* the construction by recovering the 19 producers.
  So the monoamine increment reduces to "the 19 aminergic neurons → end organs expressing a monoamine
  GPCR" (end-organ-as-target only), reusing the 14 Bentley pairs. Defer behind the NP increment.

### Feasibility / plan

- **Substrate (the one real build task, as in D1):** a whole-body NPP + GPCR expression layer in the
  existing `cell,gene_symbol,wbgene` format. Non-neuronal cells from the **Sci Adv 2023 whole-body
  adult atlas** (primary; 180 cell types — see prior-art table), binarized at a CeNGEN-calibrated
  cutoff; **neurons keep CeNGEN threshold-4 unchanged**, so the neuron↔neuron sub-block stays
  byte-identical to Ripoll. Vendor it under `data/` with a MANIFEST, exactly as `kaletsky-2018-…` was.

> **Data-availability check (verified 2026-12-30).** The atlas data *is* public, but not as a
> ready-to-binarize table — two caveats that make D2a heavier than D1's tidy-CSV substrate:
> - **Expression** is downloadable as a **processed single-cell RDS object** (GEO **GSE226715**, 3 N2
>   young-adult replicates; raw reads **PRJNA941276**). There is **no per-cell-type matrix download**
>   — `wormseq.org` is interactive browse-only. So D2a must load the RDS in R and compute per-cell-type
>   pseudobulk / percent-expressing, then binarize. Feasible (standard Monocle3/Seurat), but it adds an
>   R-side aggregation step and its own vintage note (young-adult herm, N2, scRNA — dropout caveat).
> - **The external L-R comparator is browse-only.** The published cell2cell / Tensor-cell2cell CCI-LR
>   network (all 180 cell types) is delivered through `wormseq.org`, **not** as a named downloadable
>   table, and it uses the **authors' own curated C. elegans LR database — independent of Beets**
>   (so it cross-validates the *idea* of an end-organ edge, not the exact NPP×GPCR pairs). External
>   validation therefore means re-running cell2cell (authors' open tool) or a qualitative check against
>   their validated predictions (e.g. motor-neuron→muscle `adm-2`/`cle-1`/`sup-17` → `pat-2`/`pat-3`),
>   not a table diff. **The internal Ripoll-reproduction self-check (free, exact) stays the primary
>   guard;** the external comparator is a weaker, qualitative secondary.
- **Engine:** `derive_neuropeptide_edges`, unchanged.
- **Ligand–receptor:** the 92 Beets 2023 pairs already in CIRCE (`npp_gpcr_pairs.csv`), unchanged.
- **New datasets:** e.g. `circe_derived_neuropeptide_endorgan_lr` (NPP), later
  `circe_derived_monoamine_endorgan` (monoamine targets) — `neuropeptidergic`/`monoaminergic`
  connection types already exist; **schema impact nil**. End organs are already `Cell`s with
  `cell_type ∈ {muscle, other}`, WBbt-grounded.
- **Two-tier validation:**
  - *Internal (free):* the neuron↔neuron sub-block of the whole-body derivation **must reproduce
    Ripoll's 53,558-edge long-range network exactly** — proves merging the non-neuronal substrate did
    not perturb the neuron rows (same standard the male/herm self-check meets).
  - *External:* compare the new end-organ edges against the Sci Adv atlas's **own published body-wide
    ligand–receptor cell–cell communication inference** — an independent network comparator (cf. Part
    C vs Fenyves S1).
- **Edge semantics:** diffusion-limited *potential* edges, no spatial/synaptic specificity — a
  distinct modality, its own dataset, never merged with wired edges (exactly as the existing NP/
  monoamine layers).

### Suggested D2 sub-increments

1. **D2a — whole-body NPP+GPCR substrate** — **DONE.** Vendored the Ghaddar 2023 atlas per-cell-type
   NPP/GPCR expression table (`data/ghaddar-2023-whole-body/`, from the Zenodo 7957281 `.h5ad`, not the
   annotation-free GEO RDS) + MANIFEST + extractor; aggregated in-build to WBbt-grounded tissue groups;
   proved the neuron sub-block reproduces Ripoll's LR network exactly.
2. **D2b — derive & ingest `circe_derived_neuropeptide_endorgan_lr`** — **DONE.** End-organ ⇄ neuron NP
   edges shipped as a 2 %/5 % sensitivity pair; characterized in `analysis/partd_endorgan_neuropeptide/`.
3. **D2c — monoamine end-organ targets** (19 aminergic neurons → GPCR-expressing end organs) — **DONE.**
   Thin by nature (monoamine GPCRs are largely neuronal); shipped as a 2 %/5 % sensitivity pair.

---

## D3 — Sensory / proprioceptive afferent (end organ→neuron), curated

> **Status: IMPLEMENTED (2026-12-30).** Curated non-GPCR growth-factor (IIS + TGF-β) and
> mechanosensory edges, grounded in primary literature (`data/curated-growth-factor-tgfb/`,
> `ingest/growth_factor.py`). Schema additions: `GrowthFactorReceptorPair` entity + `pathway`/
> `receptor_kind`/`ligand_role`/`citation` slots; `neuroendocrine` + `mechanosensory` connection
> types; `literature_curated` evidence type; `growth_factor_ligand`/`_receptor`/`mechanoreceptor`
> gene categories. Ships **16 ligand→receptor pairs** (IIS: 11 ILPs→DAF-2 agonist/antagonist; TGF-β:
> DAF-7→DAF-1/DAF-4, DBL-1→SMA-6/DAF-4) and **91 curated edges** across two datasets —
> `curated_rtk_tgfb` (90 `neuroendocrine`) + `curated_mechanosensory` (1): ASI→ASJ (INS-6),
> ASI→RIM/RIC (DAF-7), 39 VNC motor neurons→hyp7 (DBL-1 body size) + →intestine (immunity), and
> body-wall-muscle→DVA (TRP-4). Two end-organ cells minted (hyp7 WBbt:0005734, body_wall_muscle
> WBbt:0005813). Concrete cell-level, classic-paper curation. Writeup: `analysis/partd_growth_factor_tgfb/`.

### Why / Feasibility

Two kinds of edge are mechanistic rather than NPP×GPCR-derivable, so they are curated, not derived:

- **RTK / TGF-β endocrine axes** (moved here from D2): intestinal insulin-like peptides (`ins-*`,
  `daf-28`) → neuronal **DAF-2** (a receptor tyrosine kinase, not a GPCR), and `daf-7` → DAF-1/DAF-4.
  These dominate the intestine→neuron longevity/dauer/metabolism signaling but are invisible to the
  Beets peptide–GPCR map (`npp_gpcr_pairs.csv` has zero `ins-*`/`daf-28` rows). A small curated
  ligand–receptor set with explicit citations, grounded like the muscle receptor curation.
- **Sensory / proprioceptive feedback:** muscle **stretch → DVA** via TRP-4; stretch-activated
  signaling to motor neurons; hypodermal / intestinal **stress → neuron** signaling.

Both are entered as a small, WBbt-grounded, literature-curated edge set with explicit citations (the
`external-term-lookup` skill grounds the organ terms). Lowest priority; include for completeness of
"to **and** from neurons."

---

## Method caveats to design in up front (per CLAUDE.md analysis conventions)

- **No non-neuronal ground truth for threshold calibration.** CeNGEN gave Part C / Morillo a labeled
  set to calibrate the binarization cutoff; intestine/hypodermis have no equivalent. D1's curated
  muscle-receptor truth is the one place calibration *can* be validated — calibrate there, then carry
  the method (with stated uncertainty) to D2. **D2's built-in guard:** neurons keep CeNGEN unchanged,
  so the derived neuron↔neuron sub-block must reproduce Ripoll's published long-range network exactly;
  any drift there flags a substrate-merge bug before any end-organ edge is trusted.
- **Substrate choice is pivotal** (Sci Adv single-cell adult vs Kaletsky bulk adult vs Cao larval) —
  state the choice, run the headline under at least one alternative substrate, and report if it flips.
- **Humoral edges ≠ wired edges** — distinct modality, distinct dataset, never conflated.
- **Stage/sex/platform mixing** (Cao L2, others adult; snRNA vs scRNA dropout differences; herm-only
  atlases) — the same documented vintage caveat as existing layers; a male end-organ layer would need
  a male non-neuronal atlas, which does not yet exist (watch-list).
- **Glutamatergic over-call** (Part C's GluCl issue) carries into D1 — same low-confidence flag.
  **Adjudicated (2026-12-31):** the BWM glutamate→GluCl layer stays `unpredicted` — no independent
  expression or physiological support for GluCls on body-wall muscle (see the D1 status block's
  *Glutamate hold — literature adjudication*). The atlas ≥1-CPM detection is not curated in.

## Grounding

End organs already have WBbt terms (body-wall muscle, intestine, hyp7 hypodermis, …) and most appear
as `Cell`s in the Cook datasets already; grounding is confirm-not-create via `external-term-lookup`.

## Suggested increment order

1. **D1** — muscle NMJ sign (reuses Part C; self-validating against curated muscle receptors). **DONE**
   (body-wall + pharyngeal + enteric, both sexes; #118/#119/#120/#121).
2. **D2** — neuroendocrine end-organ ⇄ neuron NPP edges (reuses `derive_neuropeptide_edges` + Beets
   2023; new whole-body substrate; internal self-check vs Ripoll + external vs the Sci Adv L-R
   network). Sub-increments **D2a** substrate+self-check → **D2b** derive/ingest/validate NP edges →
   **D2c** monoamine end-organ targets.
3. **D3** — curated non-GPCR endocrine (insulin→DAF-2, DAF-7→DAF-1/4) + proprioceptive/stress afferents.

Related: [[partc-predicted-sign-derivation]], [[cengen-expression-ingest]], the contactome layer
(Part A, the anatomical gate), and the Ripoll-Sánchez neuropeptide / monoamine layers.
