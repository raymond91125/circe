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
- **D2 — Neuroendocrine end-organ ⇄ neuron connectome (extend the NPP×GPCR / monoamine layers):**
  admit end organs as source **and** target nodes in the predicted neuropeptide and monoamine
  signaling networks, using a whole-tissue expression atlas and the existing Beets 2023 ligand–
  receptor map. Captures the dominant (secreted, non-synaptic) end-organ ↔ neuron axis — e.g.
  intestinal insulin-like peptides → neuronal DAF-2. *(PROPOSED — see D2.)*
- **D3 — Sensory / proprioceptive afferent (end organ→neuron), curated:** a small literature-curated
  edge set for mechanosensory / stress feedback that is not expression-derivable (muscle stretch →
  DVA via TRP-4; hypodermal/intestinal → neuron stress signaling). *(PROPOSED — see D3.)*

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
| **Whole-body adult atlas** — *Whole-body gene expression atlas of an adult metazoan*, Sci Adv 2023, [`10.1126/sciadv.adg0506`](https://www.science.org/doi/10.1126/sciadv.adg0506) | **Adult** scRNA-seq | **159 cell types, all tissues** (intestine, hypodermis, body-wall + non-striated muscle, …) | **Primary.** Adult (matches Cook); **already infers body-wide ligand–receptor cell-cell communication** → both substrate *and* an independent comparator for D2. |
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
> (18 glutamatergic pre-neurons) inhibitory; left `unpredicted` pending electrophysiological
> adjudication (watch-list).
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

> **Status: PROPOSED.** The dominant end-organ ↔ neuron axis; extends existing predicted layers.

### Why (biological significance)

Most end-organ ↔ neuron signaling is **secreted, not wired**: the intestine is a major endocrine
organ (≈40 insulin-like peptides, DAF-28 → neuronal DAF-2; stress/immunity/longevity signals), the
hypodermis signals in molting and metabolism, and neurons signal back to all of them via neuropeptides
and monoamines. None of this is a synapse, so it belongs in CIRCE's **predicted extrasynaptic** layers,
not the connectome — and those layers are currently neuron-only.

### Feasibility

- **Node set:** add end organs as source/target nodes in the Ripoll-Sánchez-style NPP×GPCR network
  and the monoamine network.
- **Expression:** replace the neuron-only matrix with the Sci Adv whole-body atlas (primary) /
  Kaletsky (comparator) for non-neuronal cells; neurons keep CeNGEN.
- **Ligand–receptor:** Beets 2023 (unchanged); monoamine GPCRs from the existing monoamine layer.
- **Comparator:** the Sci Adv atlas publishes its own body-wide cell-cell ligand–receptor inference —
  a rare chance to validate CIRCE's derived edges against an independent published network (cf. how
  Part C validated against Fenyves S1).
- **Edge semantics:** these are diffusion-limited *potential* signaling edges with no spatial/synaptic
  specificity — labeled a distinct modality exactly as the existing NP/monoamine layers are, never
  merged with wired edges. The contactome (Part A) is the available anatomical gate for short-range cases.

---

## D3 — Sensory / proprioceptive afferent (end organ→neuron), curated

> **Status: PROPOSED.** Small curated set; not expression-derivable.

### Why / Feasibility

A handful of well-established feedback edges are mechanistic rather than expression-predictable:
muscle **stretch → DVA** via TRP-4 (proprioception); stretch-activated signaling to motor neurons;
hypodermal / intestinal **stress → neuron** signaling. These are best entered as a small, WBbt-grounded,
literature-curated edge set with explicit citations (the `external-term-lookup` skill grounds the organ
terms), not a derived layer. Lowest priority; include for completeness of "to **and** from neurons."

---

## Method caveats to design in up front (per CLAUDE.md analysis conventions)

- **No non-neuronal ground truth for threshold calibration.** CeNGEN gave Part C / Morillo a labeled
  set to calibrate the binarization cutoff; intestine/hypodermis have no equivalent. D1's curated
  muscle-receptor truth is the one place calibration *can* be validated — calibrate there, then carry
  the method (with stated uncertainty) to D2.
- **Substrate choice is pivotal** (Sci Adv single-cell adult vs Kaletsky bulk adult vs Cao larval) —
  state the choice, run the headline under at least one alternative substrate, and report if it flips.
- **Humoral edges ≠ wired edges** — distinct modality, distinct dataset, never conflated.
- **Stage/sex/platform mixing** (Cao L2, others adult; snRNA vs scRNA dropout differences; herm-only
  atlases) — the same documented vintage caveat as existing layers; a male end-organ layer would need
  a male non-neuronal atlas, which does not yet exist (watch-list).
- **Glutamatergic over-call** (Part C's GluCl issue) carries into D1 — same low-confidence flag.

## Grounding

End organs already have WBbt terms (body-wall muscle, intestine, hyp7 hypodermis, …) and most appear
as `Cell`s in the Cook datasets already; grounding is confirm-not-create via `external-term-lookup`.

## Suggested increment order

1. **D1** — muscle NMJ sign (reuses Part C; self-validating against curated muscle receptors).
2. **D2** — neuroendocrine end-organ ⇄ neuron (reuses NP/monoamine layers + Beets 2023; validate vs
   the Sci Adv published L-R network).
3. **D3** — curated proprioceptive/stress afferents.

Related: [[partc-predicted-sign-derivation]], [[cengen-expression-ingest]], the contactome layer
(Part A, the anatomical gate), and the Ripoll-Sánchez neuropeptide / monoamine layers.
