# Curated male copulatory-circuit monoamine layer — Part D D4

Hand-curated, literature-grounded **monoaminergic** edges of the *C. elegans* male copulatory
circuit — the neuromodulatory layer the male EM wiring (Cook et al. 2019) cannot see. Male-specific,
adult. Consumed by `build/assemble.py` (dataset `curated_male_monoamine`, connection type
`monoaminergic`; reuses the `read_growth_factor_edges` generic reader and the D2c
`monoamine_receptor_pairs`).

## Why curated, not derived

The D2 end-organ layers are *derived* from a whole-body expression atlas, but **no male non-neuronal
expression atlas exists** (Morillo 2025 is neurons-only; Ghaddar 2023 / Gao 2024 / CeNGEN are
hermaphrodite — see `docs/proposals/part-d-prospective-d4-male-d3-deepening.md`). So the male
end-organ signalling layer is built by **curation from the classic male-mating literature** (Loer,
Garcia, Barr labs), not by expression prediction. Monoamine biosynthesis is restricted to a few
neurons / support cells, so these producer→target edges are well defined.

## Files

| file | contents |
|---|---|
| `edges.csv` | 19 curated directed edges (`source, target, connection_type, pathway, ligand, receptor, mechanism, citation`) |

## Edges (19)

| pathway | edges | source → target | monoamine → receptor | citation |
|---|---|---|---|---|
| male-serotonergic | 6 | CP1–6 → diagonal muscle | serotonin → SER-1 (MOD-1 opposing) | Carnell 2005 J Neurosci 25:10671; Loer & Kenyon 1993 J Neurosci 13:5407 |
| male-dopaminergic | 12 | ray R5A/R7A/R9A (L/R) → PCB (L/R) | dopamine → DOP-2/DOP-3 | Correa 2012 PLoS Genet 8:e1003015 |
| male-dopaminergic | 1 | spicule socket cell → gonad | dopamine (receptor unresolved) | LeBoeuf 2014 eLife 3:e02938 |

- **CP → diagonal muscle** is modelled against a minted `diagonal_muscle` group node
  (WBbt:0005815), mirroring D3's `body_wall_muscle` tissue node — the serotonergic modality is a
  class relationship (CP neurons drive the diagonal musculature for mating "turning"), and the EM
  CP→dgl wiring in Cook 2019 is sparse/partial (6 synapses), so a group target is the faithful level.
- **ray → PCB** uses the dopaminergic A-type ray neurons (R5A/R7A/R9A); dopamine acts
  extrasynaptically on DOP-2/DOP-3 to brake the cholinergic spicule-protraction loop. Enumerated over
  L/R (neuromodulation is not lateralised). Receptor field = `dop-3` (DOP-2/DOP-3 both in Correa 2012).
- **spicule socket → gonad** is the novel non-neuronal monoamine source: the socket support cells
  (minted `spicule_socket`, WBbt:0005309) supply dopamine required for sperm release; the receptor is
  not resolved in the literature, so the `receptor` field is left empty.

## Minted male end-organ cells (WBbt-grounded)

- `diagonal_muscle` → **WBbt:0005815** (diagonal muscle, male tail) — serotonergic CP target.
- `spicule_socket` → **WBbt:0005309** (spicule socket cell) — dopaminergic sperm-release source.

## Scope / caveats

- **Curated monoaminergic potential, not observed synapses.** KG-only, like the D2c derived monoamine
  end-organ layer and D3 — scoped out of the hermaphrodite monoamine viz projection
  (`monoamine_cells_projection` / `_connections_projection` filter to `ripoll_2023_monoamine`).
- **Male, adult.** Receptors (SER-1, DOP-2/DOP-3) are the D2c Bentley monoamine-receptor pairs,
  WBGene-grounded there.
- **Non-exhaustive first cut.** The ACh/glutamate transmitter edges of the spicule circuit (SPC/PCB/
  PCA; LeBoeuf 2014) are deferred — they re-annotate wired Cook-2019 synapses rather than adding a
  modality EM can't see. Octopamine/tyramine → male end organ: no named source→target edge in the
  literature (genuine gap).

Citations verified against PubMed/journal pages (Carnell 2005, Loer & Kenyon 1993, Correa 2012,
LeBoeuf 2014 all confirmed).
