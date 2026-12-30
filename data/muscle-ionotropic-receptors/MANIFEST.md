# Muscle ionotropic-receptor expression (Part D, #116)

Curated postsynaptic ionotropic-receptor (LGIC) expression for the *C. elegans* muscle classes with a
**textbook ionotropic complement** — body-wall, pharyngeal (pm4/pm5), and enteric/defecation muscle —
the muscle substrate for Part C's predicted chemical-synapse sign. Issue #116 (Part D — end-organ
signaling); proposal `docs/proposals/part-d-end-organ-signaling.md`.

## Why this layer exists

CeNGEN (hermaphrodite) and Morillo 2025 (male) profile **neurons only**. Every neuromuscular junction
(NMJ) in the connectome therefore has an unmeasured postsynaptic cell, and the Part C sign engine
returns `unpredicted` for it — NMJs were the single biggest coverage hole Part C identified. This
layer supplies the missing muscle receptor expression so the *same* engine (`synapse_sign.py`) signs
those NMJs. It is a provenance dataset (`fenyves_derived_synapse_sign_muscle`, plus its male
counterpart `fenyves_derived_synapse_sign_muscle_male`), kept separate from the CeNGEN-derived
neuron→neuron layer because the substrate source differs.

## Why curated (not atlas-derived)

These muscle receptor complements are small, individually cloned, and textbook — so they are the one
place a non-neuronal sign prediction has a **curated ground truth** to stand on. Unlike the neuron
atlases there is no CeNGEN-style labelled set to calibrate a non-neuronal expression cutoff against,
so the layer uses the curated receptor sets as the high-confidence anchor. The body-wall subset has
been independently **cross-validated** against the Kaletsky 2018 atlas (6/6 receptors corroborated,
95.7% of NMJs identically signed — `analysis/partd_muscle_substrate_crosscheck/`).

## The curated receptor sets

All are postsynaptic receptors at the NMJ; transmitter/ion are inherited from the audited ionotropic
catalog (the build cross-checks and aborts on any mismatch).

### Body-wall muscle (95 cells, `BWM-{DL,DR,VL,VR}NN`)

| Gene | Complex | Transmitter | Ion | Sign |
|------|---------|-------------|-----|------|
| `unc-38` / `unc-63` / `unc-29` / `lev-8` | L-AChR (levamisole-sensitive nAChR) | acetylcholine | cation | excitatory |
| `acr-16` | N-AChR (homomeric nAChR) | acetylcholine | cation | excitatory |
| `unc-49` | GABA-A receptor | GABA | anion | inhibitory |

No ACh-gated anion and no body-wall GluR → cholinergic (DA/DB/VA/VB/AS) **excitatory**, GABAergic
(DD/VD) **inhibitory**, glutamatergic **unpredicted** (conservative; avoids the Part C GluCl over-call).

### Pharyngeal muscle pm4 (metacorpus) + pm5 (isthmus)

| Gene | Complex | Transmitter | Ion | Cells | Sign |
|------|---------|-------------|-----|-------|------|
| `eat-2` | EAT-2/EAT-18 pharyngeal nicotinic | acetylcholine | cation | pm4, pm5 | excitatory |
| `avr-15` | GluCl (GluClα2) | glutamate | anion | pm4, pm5 | inhibitory |
| `glc-2` | GluCl (GluClβ) | glutamate | anion | pm4 only | inhibitory |

Reproduces the textbook pharyngeal motor control: cholinergic (MC/M1/M2/M4/I1) → **excitatory**, M3
(glutamatergic) → **inhibitory** (GluCl), ACh+Glu co-transmitters (e.g. M5) → **complex**. pm4/pm5 are
the well-characterized core; other pharyngeal cells (pm1/2/3/6/7) have no textbook complement and stay
`unpredicted`.

### Enteric / defecation muscle

| Gene | Complex | Transmitter | Ion | Cells | Sign |
|------|---------|-------------|-----|-------|------|
| `exp-1` | GABA-gated **cation** channel | GABA | cation | intestinal (`intmuL/R`) + anal depressor (`mu_anal`, `analdep`), defecation aggregate | **excitatory** |
| `lgc-35` | GABA-gated **cation** channel | GABA | cation | sphincter (`mu_sph`) | **excitatory** |

The **textbook exception** to "GABA = inhibitory": DVB (GABAergic) → enteric muscle is **excitatory**,
because the enteric muscles express GABA-gated *cation* channels (Beg & Jorgensen 2003; Jobson 2015).

Citations are in `muscle_receptor_curation.csv` (BWM: Fleming 1997, Richmond & Jorgensen 1999, Bamber
1999, Culetto 2004, Francis 2005, Touroutine 2005, Towers 2005, Boulin 2008; pharyngeal: Dent 1997,
Laughton 1997, McKay 2004, Raizen 1995; enteric: Beg & Jorgensen 2003, Jobson 2015).

**Deliberate omissions.** `lev-1` is a bona-fide L-AChR subunit but is absent from the audited
catalog (keyed under symbol `acr-1`), so it is not emitted; it does not change any sign. `glc-2` is
restricted to pm4 (Laughton 1997), not pm5. The enteric sphincter does **not** express `exp-1` (Beg
2003), so it is a separate class using `lgc-35`.

## Scope

- **Covered:** body-wall (95 cells), pharyngeal pm4/pm5 (8 cells), enteric (6 cells) — the muscle
  classes with a curated textbook receptor complement.
- **Not covered (follow-ons):** other pharyngeal muscles (pm1/2/3/6/7), vulval/uterine muscle (`vm*`),
  and the male-specific sex muscles. These have no textbook ionotropic complement, so their NMJs stay
  `unpredicted`.
- **Both sexes.** Every curated complement here is sex-neutral (not known to be dimorphic), so the
  same file drives both the hermaphrodite muscle pass (`fenyves_derived_synapse_sign_muscle`) and the
  male muscle pass (`fenyves_derived_synapse_sign_muscle_male`); only the presynaptic NT differs.

## Files

| File | Content |
|------|---------|
| `muscle_receptor_curation.csv` | Curated receptor sets — `gene_symbol,receptor_complex,transmitter,ion,muscle_class,citation`. Source of truth for the gene set and per-class cell assignment. |
| `build_muscle_ionotropic_receptor_expression.py` | Generator: curation × per-class cell lists (BWM from `../neuron-graph/neurons.json`; pharyngeal/enteric are fixed anatomy), WBGene + transmitter/ion cross-checked against `../cengen-ionotropic-receptors/ionotropic_receptor_genes.csv`. |
| `muscle_ionotropic_receptor_expression.csv` | Output — `cell,gene_symbol,wbgene`, 596 rows (109 muscle cells). Drops into the Part C sign engine. |

## Reproduce

```
python -I data/muscle-ionotropic-receptors/build_muscle_ionotropic_receptor_expression.py
```

Deterministic (sorted output); no external downloads — the curation and referenced tables are committed.
