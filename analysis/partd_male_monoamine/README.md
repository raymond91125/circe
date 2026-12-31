# Curated male copulatory-circuit monoamine layer (Part D, D4)

The **male** end-organ signalling that CIRCE could not reach before: the neuromodulatory
(monoaminergic) layer of the male copulatory circuit — serotonin and dopamine acting on the
male-specific sex muscles and spicule apparatus. This is the male counterpart to the hermaphrodite
end-organ layers (D2), but built by a different route.

## Why curated (and why *only* curated)

A deep literature dive (scoping: `docs/proposals/part-d-prospective-d4-male-d3-deepening.md`)
established that the **expression-derived** male end-organ layer is **data-blocked**: no male
non-neuronal single-cell atlas exists (Morillo 2025 is neurons-only; Ghaddar 2023 / Gao 2024 /
CeNGEN are hermaphrodite). So male sex muscles, gonad and copulatory structures cannot be given
per-cell-type ligand/receptor expression. But the male mating circuit is one of the best
*cell-resolved* neuromodulatory circuits in the worm, and **all 149 male-only cells are already
WBbt-grounded** — so the curated route needs zero new neuron cells (only two end-organ nodes minted).

One dataset, regenerate with `uv run python analysis/partd_male_monoamine/summarize.py`:

| dataset | connection type | edges |
|---|---|---|
| `curated_male_monoamine` | `monoaminergic` | **19** |

## The edges

| pathway | edges | source → target | monoamine → receptor | citation |
|---|---|---|---|---|
| serotonergic | 6 | CP1–6 → diagonal muscle | serotonin → SER-1 (MOD-1 opposes) | Carnell 2005; Loer & Kenyon 1993 |
| dopaminergic | 12 | ray R5A/R7A/R9A (L/R) → PCB | dopamine → DOP-2/DOP-3 | Correa 2012 |
| dopaminergic | 1 | **spicule socket cell → gonad** | dopamine | LeBoeuf 2014 |

**The novel piece is the non-neuronal dopamine source** (spicule socket cell → gonad): monoamine
signalling from a *support cell*, not a neuron, required for sperm release — exactly the kind of edge
the wiring diagram and a neuronal atlas both miss. The serotonergic CP → diagonal-muscle edge is the
classic male "turning" driver (ventral tail-curl); the dopaminergic ray → PCB edges are the braking
arm of the spicule-protraction loop.

## What this is — and is not

- **Curated neuromodulatory *potential*, not observed synapses.** KG-only, scoped out of the
  hermaphrodite monoamine viz (which stays at 2881 neuron↔neuron edges), exactly like the D2c derived
  monoamine end-organ layer and D3.
- **The modality EM can't see.** The male EM wiring (Cook 2019) has the cholinergic spicule synapses
  but no transmitter identity and no extrasynaptic monoamine edges; this layer supplies them. (Its
  CP→dgl wiring is sparse — 6 synapses — so CP→diagonal-muscle is modelled at the group level, a
  minted `diagonal_muscle` node, as D3 did with `body_wall_muscle`.)
- **A conservative first cut.** The ACh/glutamate transmitter annotations of the SPC/PCB/PCA spicule
  circuit (LeBoeuf 2014) are deferred — they re-annotate wired synapses rather than add a new
  modality. Octopamine/tyramine → male end organ has no named edge in the literature (a real gap).
- **Male, adult.** Receptors reuse the D2c Bentley monoamine-receptor pairs (SER-1, DOP-2/DOP-3).

## Prior art

The male mating circuit's serotonin (Loer & Kenyon 1993; Carnell 2005), dopamine (Correa 2012;
LeBoeuf 2014) and spicule-circuit wiring (Garcia lab) are well studied. CIRCE's contribution is a
**grounded, machine-readable** encoding of these producer→target monoamine edges with explicit
WBbt/receptor identifiers and per-edge citations, sitting beside the male wired connectome and the
derived male neuropeptide layer in one graph.
