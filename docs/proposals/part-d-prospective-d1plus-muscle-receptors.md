# Part D prospective increment — D1+ curated muscle-receptor layer (sex / egg-laying / residual pharyngeal)

**Status: SCOPED (not yet built).** Deep-dive scoping of the *second* D1 held item — the **uncurated
muscle classes** that Part D increment 1 left `unpredicted` for lack of a curated ionotropic
complement (male copulatory muscles, vulval/uterine muscles, residual pharyngeal cells). Companion to
the shipped D1 muscle layer (`data/muscle-ionotropic-receptors/`, datasets
`fenyves_derived_synapse_sign_muscle{,_male}`) and to the D4 curated male monoamine layer
(`data/curated-male-monoamine/`), whose fast-cholinergic counterpart this would be.

> **Contrast with the D1 glutamate hold (closed, #128).** That hold stayed `unpredicted` because the
> evidence argued *against* signing (no GluCl on body-wall muscle). This one is the opposite: it was
> held only for *absence of a curated complement*, and the literature in fact **supplies** one for most
> of it. This is a genuine build candidate, not a dead end.

---

## Motivation

Part C/D1 leave a chemical NMJ `unpredicted` whenever the postsynaptic muscle has no receptor
substrate. D1 curated that substrate for body-wall muscle (both sexes), pharyngeal pm4/pm5, and
enteric muscle. The muscle NMJs still unsigned fall onto three groups:

| Group | Chemical NMJs onto the group | Curatable fraction |
|---|---|---|
| Male copulatory muscles | 144 (real cells; +115 onto aggregate roll-up nodes) | **90 cholinergic** |
| Residual pharyngeal (pm1/2/3/6/7/8) | 67 | ~17 cholinergic (pm3) |
| Vulval / uterine muscles | 19 | 18 cholinergic |

All target muscle cells are **already WBbt-grounded** in the connectome (via the `anatomy` field) — no
cell minting required. Counts are from `outputs/connectome.json` (cross-dataset chemical NMJs;
transmitter via neuron-graph nt-curated + Wang male/herm atlas, decoded with `synapse_sign.py`).

---

## The curatable signal, by group

### 1. Male copulatory muscles — cholinergic → nicotinic → excitatory. **STRONG (90 NMJs).**

The male sex muscles express the levamisole-sensitive heteromeric nAChR (**UNC-29/UNC-38/LEV-1**) and
the homomeric **ACR-16** receptor; the two pathways are redundant in the mating circuit
(`unc-29(lf);acr-16(0)` double-mutant males are paralyzed and reach only ~15 % of wild-type mating
potency). `acr-16::YFP` is reported in male-specific muscles including the spicule protractors, and
restoring UNC-29 in the sex muscles lengthens vulval-contact duration. → ACh is **excitatory** here,
exactly the body-wall pattern.

- **90 cholinergic NMJs** onto **33 copulatory-muscle cells** from **37 neurons**. Dominant
  presynaptic sources: **PCB, SPC, CP1–6, ray-neuron R\*A/R\*B, PVZ** — the known spicule / posterior
  mating motor set.
- Target cells (all WBbt-grounded), by muscle type: dorsal/ventral spicule protractors (`dsp`/`vsp`,
  WBbt:0004886 / WBbt:0004912), spicule retractors (`dsr`/`vsr`), gubernacular erector/retractor
  (`gec`/`grt`), oblique (`pol`/`aob`/`pil`/`pob`, e.g. WBbt:0003790/0003791), diagonal (`dgl`,
  WBbt:0008381), anal/sphincter (`mu_anal` WBbt:0004292, `mu_sph`), `cdl`.
- Refs: Liu, LeBoeuf & Garcia 2007 *J Neurosci* 27(6):1411 (ACR-16 + UNC-29 in sex muscles; GAR-3 Gαq
  enhances nicotinic drive); Garcia-lab spicule-circuit work *PLoS Genet* 2011 7(3):e1001326;
  WormBook *Male mating behavior*.

### 2. Vulval / uterine muscles — cholinergic → nicotinic → excitatory. **MODERATE (18 NMJs).**

VC (and VA/VB) cholinergic motor neurons drive vulval-muscle contraction through **UNC-29** nAChRs;
expressing functional UNC-29 in vulval muscle confers nicotinic-agonist sensitivity. **Caveat —
modulatory, not obligatory:** `unc-29` mutants still lay eggs, so muscle nAChRs *promote* contraction
but are not strictly required, and neuronal receptors contribute. The serotonergic HSN input and the
`ser-1`/`gar-2` component act through **GPCRs → out of scope** for the ionotropic sign engine.

- **18 cholinergic NMJs** onto **5 vulval/uterine cells** (vm1/vm2/um1/um2) from VC4/VC5, VA7, VB6
  (+ HSN ACh co-transmission). Sign **excitatory**, tagged lower-confidence.
- Refs: Egg-laying WormBook (NBK19787); Kim et al. 2001 *Genetics* (nicotinic receptors in egg-laying,
  PMID 11290716).

### 3. Residual pharyngeal (pm3) — MC/I1 cholinergic → EAT-2 nicotinic → excitatory. **PARTIAL (17 NMJs).**

`eat-2` encodes the nAChR subunit postsynaptic to the MC cholinergic input to pharyngeal muscle;
pm3 receives MC/M1/I1 cholinergic innervation → **excitatory**. pm6 is glutamate-responsive at the
pm5/pm6 junction but its subunit is not pinned; **pm1/pm2/pm7/pm8 are thinly characterized**.

- **17 cholinergic NMJs** onto pm3 cells from M1, I1L/R, RIP. Refs: McKay et al. 2004 (EAT-2 in
  pharyngeal muscle postsynaptic to MC); Avery/Raizen pharynx physiology; reuse the existing `eat-2`
  curation row from the D1 pharyngeal increment.

---

## Build-ready curated receptor table

Reuses the D1 machinery verbatim: extend `data/muscle-ionotropic-receptors/muscle_receptor_curation.csv`
and the expanded-expression builder; the `synapse_sign.py` engine and the
`fenyves_derived_synapse_sign_muscle{,_male}` datasets are **unchanged** (muscle-cell count grows). All
genes grounded via the WS298 geneIDs flatfile ([[wbgene-grounding-method]]):

| Gene | WBGene | Receptor | Transmitter | Ion | Applies to |
|---|---|---|---|---|---|
| `acr-16` | WBGene00000055 | homomeric nAChR | acetylcholine | cation | male copulatory muscle |
| `unc-29` | WBGene00006765 | nAChR (lev) | acetylcholine | cation | male copulatory + vulval/uterine |
| `unc-38` | WBGene00006774 | nAChR α (lev) | acetylcholine | cation | male copulatory muscle |
| `unc-63` | WBGene00006797 | nAChR α (lev) | acetylcholine | cation | male copulatory muscle |
| `lev-1`  | WBGene00002974 | nAChR non-α (lev) | acetylcholine | cation | male copulatory muscle |
| `eat-2`  | WBGene00001133 | nAChR (MC) | acetylcholine | cation | pharyngeal pm3 (reuse D1 row) |

**Sign outcome:** ACh + cation → **excitatory** on all three groups; any ACh+GABA or ACh+glutamate
co-transmitter onto the same cell → **complex**, exactly as D1 handles co-transmission.

---

## What stays `unpredicted` (held)

- **Male glutamatergic (30 NMJs) and GABAergic (9 NMJs) onto copulatory muscle** — same caution as the
  closed BWM glutamate hold: no sex-muscle GluCl or ionotropic-GABA-R subunit evidence. Do **not** sign.
- **pm1 / pm2 / pm6 / pm7 / pm8** — no curatable ionotropic complement; pm6 glutamate response lacks a
  pinned subunit.
- **Aggregate / placeholder muscle nodes** (`DefecationMuscles`, `LegacyBodyWallMuscles`, `HMC`;
  ~115 NMJs) — roll-up nodes, not real curation targets.
- Monoaminergic/peptidergic input onto these muscles is handled elsewhere (D2c/D4, GPCR-mediated) — this
  layer is the **fast ionotropic** complement only; never conflate.

---

## Relationship to shipped layers

- **Excitatory counterpart to D4.** D4 added dopamine/serotonin (GPCR) onto the male copulatory muscles;
  this adds the fast cholinergic drive onto the *same* WBbt-grounded cells — the two compose into a
  fuller male end-organ picture without overlap (distinct connection types).
- **Same method as D1 pharyngeal/enteric.** Curated textbook ionotropic complement → engine unchanged →
  new rows on the existing muscle sign dataset. The self-validation that made D1 the method-validation
  increment applies here too (small, textbook receptor sets with primary-literature truth).

## Method caveats (per CLAUDE.md analysis conventions)

- **Curated, not derived.** No single-cell atlas resolves sex/vulval/pharyngeal muscle receptors, so
  this is literature curation (like pm4/pm5), not expression-binarization — state it explicitly.
- **Vulval nAChR is modulatory** (`unc-29` mutants still lay eggs): tag those 18 edges lower-confidence
  in the curation `mechanism`/evidence note.
- **HSN ACh co-transmission**: HSN is primarily serotonergic (GPCR, out of scope); its ACh contribution
  to vm is a co-transmitter nuance — the clean nicotinic driver is VC.
- **Citations verified at build** against PubMed/journal pages before shipping (per [[verify-current-facts]]),
  as done for D3+/D4.

---

## Recommendation

Build a single increment — **"D1+ curated muscle-receptor layer"** — signing the **~125 cholinergic
NMJs** (90 male copulatory + 18 vulval/uterine + 17 pm3) **excitatory** via the curated nAChR complement
above, leaving the male glutamatergic/GABAergic, pm1/2/6/7/8, and aggregate-node NMJs `unpredicted`.
Strongest-first, the male copulatory-muscle nicotinic layer alone (90 NMJs) is the defensible core and
could ship on its own; vulval (lower-confidence) and pm3 (small) are natural add-ons in the same PR.

**Decision needed:** (a) scope = copulatory-only vs copulatory + vulval + pm3; (b) whether to ship as
one increment or stage it.
