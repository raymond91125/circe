# Part D increment 1 — body-wall-muscle substrate cross-check

**Question.** Part D increment 1 signs the connectome's neuromuscular junctions (NMJs) onto
body-wall muscle (BWM) using a **curated** receptor substrate — the textbook L-AChR + N-AChR + UNC-49
complement ([`data/muscle-ionotropic-receptors/`](../../data/muscle-ionotropic-receptors/MANIFEST.md)).
That set is hand-curated from primary literature, not a measurement. Does an **independent, genome-wide,
adult, FACS-sorted body-wall-muscle transcriptome** agree with it?

**Atlas.** Kaletsky et al. 2018 (PLoS Genet 14(8):e1007559), `myo-3::GFP`-sorted adult body-wall
muscle; provenance in [`data/kaletsky-2018-tissue-expression/`](../../data/kaletsky-2018-tissue-expression/MANIFEST.md).
"Expressed in muscle" = the paper's own detection call (S1 Table, ≥1 CPM in ≥5 samples). The receptor
universe and cation/anion polarity are the project's audited ionotropic catalog (62 genes by WBGene);
the sign outcome is computed by calling the **real** Part C engine (`classify_sign`), not a
reimplementation.

## Prior art / method (CLAUDE.md analysis conventions)

- **Binarization.** `expressed` (detection, S1) is the correct call for a receptor-*presence*
  question; `enriched` (S8: logRPKM>5 + DE) is a specificity filter under which **no** curated
  receptor appears (0/6) — receptors are not tissue-enriched structural genes. S8 is reported as a
  floor, not the headline. This is the pivotal method choice and the conclusion is stated against it.
- **Engine, not re-derivation.** Both substrates are run through `classify_sign`; the engine's own
  `excluded` flag (presynaptic / extrasynaptic / reassigned) is honoured.
- **Surprising result treated as a red flag.** The one divergence (glutamate) is calibrated down to
  the real-edge level (axis 3) before any claim is drawn, and its most likely benign explanation
  (permissive-threshold detection / sort contamination of a classically pharyngeal channel) is stated.
- **Deterministic.** Output is sorted and byte-identical across `PYTHONHASHSEED=random`.

## Results

### Axis 1 — curated-set sensitivity: **6/6**

Every curated BWM receptor is independently detected as expressed in `myo-3`-sorted muscle
(`unc-38`, `unc-63`, `unc-29`, `lev-8`, `acr-16`, `unc-49`). None is muscle-*enriched* (0/6), as
expected. The curation has no atlas-unsupported member.

### Axis 2 — simulated BWM sign, curated vs atlas-derived substrate (same engine)

| presynaptic transmitter | curated outcome | atlas-derived outcome | |
|---|---|---|---|
| acetylcholine | excitatory | excitatory | **agree** |
| GABA | inhibitory | inhibitory | **agree** |
| glutamate | unpredicted | **inhibitory** | **differ** |

The two agree on the two transmitters that actually drive motor innervation of BWM. The atlas set adds
four more ACh-cation receptors (`acr-1`/lev-1, `acr-15`, `deg-3`, `des-2`) — none changes the
excitatory call. The single divergence is the **glutamate** layer: the atlas detects three
glutamate-gated chloride channels (`avr-14`, `glc-2`, `glc-4`) in muscle, which would sign
glutamatergic→BWM NMJs *inhibitory* where the curated set (which deliberately omits BWM glutamate
receptors — `glc-2` is classically pharyngeal) leaves them `unpredicted`.

### Axis 3 — real-edge impact on the primary connectome (`cook_2019_hermaphrodite`)

Signing every BWM NMJ twice (956 NMJs) and cross-tabulating:

| curated → atlas | n |
|---|---|
| excitatory → excitatory | 731 |
| inhibitory → inhibitory | 145 |
| out_of_scope → out_of_scope | 39 |
| **unpredicted → inhibitory** | **33** |
| **excitatory → complex** | **8** |

**915 / 956 (95.7%) are identically signed.** All 41 differences are the glutamate layer: 33 Glu-only
NMJs the atlas would turn `unpredicted`→`inhibitory`, and 8 ACh+Glu co-transmitting NMJs it would turn
`excitatory`→`complex`. They come from 18 glutamatergic pre-neurons (DVA, DVC, the six IL1s, RIML/R,
RIAR, URYDR, OLQDL, PVNL/R, PVQL, PVR, AIZL).

## Bottom line

The curated BWM substrate is **independently corroborated**: full sensitivity (6/6 receptors
detected) and identical signs on **95.7%** of BWM NMJs, including 100% of the cholinergic and
GABAergic NMJs that constitute the textbook reciprocal motor innervation. The substrates diverge on a
single, deliberately-omitted layer — a putative glutamate-gated-chloride input — affecting ~4% of
BWM NMJs. Whether that is genuine body-wall-muscle signaling or permissive-threshold detection of a
classically pharyngeal channel (`glc-2`) in a bulk FACS sort is unresolved, so the conservative
curated choice (leave glutamatergic→BWM `unpredicted`) stands; the cross-check contributes a concrete
**watch-list** — `avr-14`/`glc-2`/`glc-4` and the 18 glutamatergic pre-neurons — for a future
glutamatergic-NMJ layer to adjudicate against electrophysiology.

### Calibrate confidence

- **Robust:** the 6/6 sensitivity and the ACh/GABA sign agreement are independent of the threshold
  choice (these receptors are detected well above ≥1 CPM, and the curated receptors are the only
  catalog members for GABA→anion).
- **Threshold-dependent:** the glutamate divergence hinges on the permissive ≥1-CPM detection call and
  the inclusion of broadly/low-expressed GluCls; it does **not** survive the enriched (S8) call and is
  the kind of low-level signal a bulk sort can produce spuriously — hence framed as a candidate, not a
  correction.

## Files

| File | Content |
|------|---------|
| `crosscheck.py` | The analysis. Reads the catalog, the built curated substrate, the two Kaletsky tables, and (for axis 3) `outputs/connectome.json`; writes the two outputs below. |
| `results.json` | Full machine-readable result: meta/thresholds, per-axis findings, atlas additions, and the per-gene cross-check table. |
| `crosscheck_table.csv` | Flat per-receptor table (62 rows): transmitter, ion, excluded, in-curated-set, muscle-expressed, muscle-enriched. |

## Reproduce

```
uv run cckg build          # regenerate outputs/connectome.json (axis 3); axis 1–2 don't need it
uv run python -I analysis/partd_muscle_substrate_crosscheck/crosscheck.py
```
