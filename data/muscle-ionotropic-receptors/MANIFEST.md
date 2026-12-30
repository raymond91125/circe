# Body-wall muscle ionotropic-receptor expression (Part D, increment 1)

Curated postsynaptic ionotropic-receptor (LGIC) expression for **body-wall muscle (BWM)**, the
muscle substrate for Part C's predicted chemical-synapse sign. Issue #116 (Part D — end-organ
signaling); proposal `docs/proposals/part-d-end-organ-signaling.md`.

## Why this layer exists

CeNGEN (hermaphrodite) and Morillo 2025 (male) profile **neurons only**. Every neuromuscular
junction (NMJ) in the connectome therefore has an unmeasured postsynaptic cell, and the Part C sign
engine returns `unpredicted` for it — **1,000 of the hermaphrodite sign layer's 1,296 `unpredicted`
chemical synapses are NMJs onto body-wall muscle** (the single biggest coverage hole Part C
identified). This layer supplies the missing BWM receptor expression so the *same* engine
(`synapse_sign.py`) signs those NMJs. It is a new provenance dataset
(`fenyves_derived_synapse_sign_muscle`), kept separate from the CeNGEN-derived neuron→neuron layer
because the substrate source differs.

## Why curated (not atlas-derived) for increment 1

BWM's ionotropic receptor complement is small, individually cloned, and textbook — so it is the one
place a non-neuronal sign prediction has a **curated ground truth** to stand on. Unlike the neuron
atlases there is no CeNGEN-style labelled set to calibrate a non-neuronal expression cutoff against,
so increment 1 uses the curated receptor set as the high-confidence anchor. An atlas-derived BWM
substrate (Kaletsky 2018 four-tissue atlas, or the *Sci Adv* 2023 whole-body atlas), binarized and
**cross-validated against this curated set**, is a deferred follow-on.

## The curated receptor set

All six are postsynaptic receptors at the body-wall NMJ; transmitter/ion are inherited from the
audited ionotropic catalog (the build cross-checks and aborts on any mismatch).

| Gene | Complex | Transmitter | Ion | Sign contribution |
|------|---------|-------------|-----|-------------------|
| `unc-38` | L-AChR (levamisole-sensitive nAChR) | acetylcholine | cation | excitatory |
| `unc-63` | L-AChR | acetylcholine | cation | excitatory |
| `unc-29` | L-AChR | acetylcholine | cation | excitatory |
| `lev-8` (= `acr-13`) | L-AChR | acetylcholine | cation | excitatory |
| `acr-16` | N-AChR (homomeric nAChR) | acetylcholine | cation | excitatory |
| `unc-49` | GABA-A receptor | GABA | anion | inhibitory |

Citations are in `muscle_receptor_curation.csv` (Fleming 1997; Richmond & Jorgensen 1999; Bamber
1999; Culetto 2004; Francis 2005; Touroutine 2005; Towers 2005; Boulin 2008).

**Deliberate omissions.**
- `lev-1` is a bona-fide L-AChR subunit but is **absent from the audited ionotropic catalog**, so it
  is not emitted. It does not change any sign (the other nAChR cation subunits already make the ACh
  match cationic).
- **No glutamate receptor** on BWM: the muscle glutamate-gated chlorides `avr-15`/`glc-2` are
  pharyngeal, not body-wall, so glutamatergic→BWM NMJs are left `unpredicted` — conservative, and
  it avoids the Part C GluCl over-call.
- **No ACh-gated anion channel** on BWM, so cholinergic→BWM is cleanly excitatory (never `complex`).

Consequence — the engine reproduces the **textbook reciprocal innervation**: cholinergic motor
neurons (DA/DB/VA/VB/AS) → **excitatory**, GABAergic (DD/VD) → **inhibitory**. This is the
self-validating result that anchors Part D.

## Scope (increment 1)

- **Body-wall muscle only** (95 cells, `BWM-{DL,DR,VL,VR}NN`). Pharyngeal (`pm*`), vulval/uterine
  (`vm*`), enteric/defecation, and sex-specific muscles have their own distinct receptor sets
  (`eat-2`, `avr-15`, `exp-1`, …) and are a follow-on; their NMJs stay `unpredicted`.
- **Both sexes.** The curated BWM set is sex-neutral (BWM receptors are not known to be dimorphic), so
  the same file drives both the hermaphrodite muscle pass (`fenyves_derived_synapse_sign_muscle`) and
  the male muscle pass (`fenyves_derived_synapse_sign_muscle_male`); only the presynaptic NT differs
  per sex. The male pass yields a few `complex` NMJs where male neurons gain GABA co-transmission
  (Wang 2024 dimorphic) onto body-wall muscle, matching both an ACh-cation and the `unc-49` anion.

## Files

| File | Content |
|------|---------|
| `muscle_receptor_curation.csv` | Curated BWM receptor set — `gene_symbol,receptor_complex,transmitter,ion,muscle_class,citation`. Source of truth for the gene set. |
| `build_muscle_ionotropic_receptor_expression.py` | Generator: curation × BWM cell list (`../neuron-graph/neurons.json`), WBGene + transmitter/ion cross-checked against `../cengen-ionotropic-receptors/ionotropic_receptor_genes.csv`. |
| `muscle_ionotropic_receptor_expression.csv` | Output — `cell,gene_symbol,wbgene`, 570 rows (95 BWM cells × 6 receptors). Drops into the Part C sign engine. |

## Reproduce

```
python -I data/muscle-ionotropic-receptors/build_muscle_ionotropic_receptor_expression.py
```

Deterministic (sorted output); no external downloads — the curation and both referenced tables are
committed.
