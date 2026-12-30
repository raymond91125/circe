# Validating the Part C predicted chemical-synapse sign

CIRCE's Part C layer (PRs #97–#99) predicts an excitatory/inhibitory sign for each hermaphrodite
chemical synapse from the presynaptic fast transmitter × postsynaptic ionotropic receptor expression
(Fenyves 2020 method). This analysis asks three things, all on `cook_2019_hermaphrodite` (= WormWiring,
Fenyves' own connectome):

1. **Does it reproduce the published hermaphrodite result** (Fenyves 2020; Szilágyi/Fenyves 2026)?
2. **Does it pass a biological reality check** against *measured* functional sign (Randi 2023)?
3. **Where is it trustworthy, and where not** (confidence calibration)?

Run (after `uv run cckg build`): `uv run python -I analysis/partc_sign_validation/validate.py`.
Deterministic (verified identical across `PYTHONHASHSEED`); numbers are captured in `results.json`.
The threshold-sensitivity follow-on (Result 5) is a second script that needs the CeNGEN threshold
1–3 matrices (not vendored): `CENGEN_MATRICES_DIR=/path/to/matrices uv run python -I
analysis/partc_sign_validation/threshold_sensitivity.py` → `threshold_sensitivity_results.json`.

## Prior art (the references this reconciles with)

- **Fenyves et al. 2020** (*PLoS Comput Biol* 16:e1007974) — the method and the hermaphrodite result:
  **per synapse**, neuron→neuron, 20,589 synapses → 9,070 excitatory / 2,580 inhibitory / 3,413
  complex / 5,526 unpredicted; *"we predicted synaptic polarity for 73% of chemical synapses"*;
  E:I ≈ 3.5:1. Receptor expression was a **hand-curated binary matrix** (WormBase + WormAtlas +
  CeNGEN), with 42/62 receptor genes found expressed.
- **Szilágyi et al. 2026** (*BMC Biol* 24:167, DOI 10.1186/s12915-026-02641-4 — **Fenyves' own
  group**) — relabels the 2020 complex synapses to one sign *"based on the ratio of anion- and
  cation-gated postsynaptic receptor expression"* (ties → unknown), reporting **per connection**:
  3,638 → 1,555 excitatory / 553 inhibitory / 1,530 unknown (E:I ≈ 2.8:1).
- **Randi et al. 2023** (*Nature* 623:406) — *measured* functional sign (signed signal propagation),
  CIRCE's Part B. The only independent measured sign in the graph; used as the reality-check yardstick.
- **Hardege et al. 2023** (*J Neurosci* 43:1111) — deorphanizes ACh/choline-gated LGICs and predicts
  synaptic polarity by a *quantitative* receptor-expression ratio. Corrects three receptor assignments
  used here and corroborates the "complex" category (co-expression of E+I channels). See the dedicated
  "Hardege 2023" section below.

## Method choices (and why)

- **Two views of our sign, reported side by side.** *Raw* = the sign as stored in the KG (complex
  left unset — CIRCE's deliberate choice). *Receptor-ratio-resolved* = complex relabelled by the
  majority of matched cation vs anion receptor genes (ties → unknown), **replicating Szilágyi 2026**.
  The resolved view is the only like-for-like comparison to the published connection-level numbers;
  it is an analysis lens only and does **not** change the KG. Reporting both is the sensitivity check
  on the single most consequential method choice (how complex is handled).
- **Functional sign as the reality check.** It is the one *measured* sign available. Caveat, stated
  up front: functional sign is a **net signal-propagation effect** (possibly polysynaptic /
  extrasynaptic), not a monosynaptic ground truth — so concordance *bounds*, it does not *prove*,
  correctness. All 55→135 overlap pairs are nonetheless direct chemical synapses with a measured
  response, which is the closest monosynaptic-ish test we have.
- **Self-consistency guard.** The script recomputes each synapse's raw label from the receptor
  catalogue and asserts it matches the sign stored in the KG (**3,294/3,294 match**) — so the analysis
  is validating the shipped engine, not a re-implementation that could drift.

> **Scope note (Part D increment 1, #116).** This validation is now purely **neuron→neuron (+ other
> non-muscle)**: the ~1,000 Cook-herm NMJs onto body-wall muscle, previously carried here as
> `unpredicted` (CeNGEN has no muscle), moved to their own predicted-sign layer
> (`fenyves_derived_synapse_sign_muscle`; see Result 8). The in-scope denominator therefore drops
> 4,294 → 3,294 and `unpredicted` 1,296 → 296; **exc / inh / complex and every E:I below are
> unchanged** (muscle contributed only to `unpredicted`), so this makes the neuron→neuron comparison
> to Fenyves (also neuron→neuron) a cleaner like-for-like.

## Result 1 — once complex is resolved the same way, we ~reproduce the published result

| view | exc | inh | complex/unknown | unpredicted | definite % | E:I |
|---|---|---|---|---|---|---|
| **ours, raw** | 704 | 452 | 1,842 complex | 296 | 35.1% | 1.56 |
| **ours, receptor-ratio-resolved** | 2,122 | 669 | 207 unknown | 296 | 84.7% | **3.17** |
| Fenyves 2020 (per **synapse**) | 9,070 | 2,580 | 3,413 complex | 5,526 | 56.6% | 3.52 |
| Szilágyi 2026 (per **connection**) | 1,555 | 553 | 1,530 unknown | — | — | 2.81 |

The raw E:I (1.56) looks alarmingly flat, but that is almost entirely the **complex-handling
convention**, not a broken layer: when complex is resolved by receptor ratio — *the authors' own
method* — E:I jumps to **3.17** (between Szilágyi's 2.81 and Fenyves' 3.52). That **E:I** is the
like-for-like reproduction of the published hermaphrodite polarity balance; CIRCE's engine on current
CeNGEN, run through the same complex resolution, lands squarely between the two published values.
(Counts differ in magnitude because Fenyves tallies *synapses* and we tally *connections*; the exact
per-synapse reconciliation needs Fenyves' S1 Data — see "Not done". Definite coverage — 35.1% raw /
84.7% resolved — is now over the clean neuron→neuron scope; the high resolved coverage reflects the
aggressive complex→definite resolution, so read coverage via the E:I, not as a data-quality claim
against Fenyves' 56.6% raw.)

## Result 2 — biological reality check: glutamatergic synapses are over-called inhibitory

Predicted chemical sign vs measured functional sign (Randi 2023), on the pairs that have both:

| view | overlap | agreement | predicted-exc / measured-exc | **predicted-inh / measured-exc** | pred-exc / meas-inh |
|---|---|---|---|---|---|
| raw | 55 | 47.3% | 26 | **26** | 3 |
| resolved | 135 | 64.4% | 87 | **36** | 12 |

Resolving complex lifts agreement to 64%. But a clear residual error survives both views: we predict
**inhibitory for synapses the functional data measures as excitatory** (26 raw / 36 resolved). The
anion receptors driving these false-inhibitory calls are overwhelmingly the **glutamate-gated chloride
channels `avr-14` (21) and `glc-4` (16)** — exactly the genes CeNGEN threshold-4 calls most broadly
(`avr-14` in 68/128 classes). Caveat: Randi's *measured-inhibitory* set barely overlaps our signed
pairs (3 raw / 12 resolved of its 244), so this analysis cannot assess inhibitory **recall** — the
well-powered finding is the false-inhibitory **precision** problem, not a recall claim.

## Result 3 — confidence calibration (raw outcome by presynaptic transmitter)

| presynaptic NT | excitatory | inhibitory | complex | unpredicted | reads as |
|---|---|---|---|---|---|
| acetylcholine | 566 | 31 | 1,257 | 123 | **sane** (excitatory/complex, almost no inhibitory) |
| GABA | 1 | 83 | 65 | 41 | **sane** (inhibitory/complex, almost no excitatory) |
| glutamate | 147 | **340** | 654 | 143 | **suspect** (skews inhibitory via broad GluCls) |

(`unpredicted` here is now neuron→neuron only; the cholinergic/GABAergic NMJs onto muscle that
previously inflated it — ACh 918→123, GABA 189→41 — are signed in the Part D muscle layer, Result 8.)

Cholinergic and GABAergic sign predictions are biologically well-behaved. **Glutamatergic predictions
are the unreliable ones**: glutamate is genuinely mixed in *C. elegans*, but current threshold-4
over-represents the inhibitory GluCls (`avr-14`, `glc-4`), pulling glutamatergic synapses toward
inhibitory/complex and depressing the raw E:I. This is the same effect Fenyves themselves noted
(adding CeNGEN lowered their E:I 3.7–4.1 → 3.1); CIRCE's raw threshold-4 is a stronger dose.

## Result 4 — external validation vs Fenyves 2020 S1 Data (logic check + data-vintage)

Fenyves' S1 Data (xlsx, ~1 MB, `linkgroup.hu`, sha256 in `results.json`; a validation reference, **not
vendored** — give its path via `$FENYVES_S1`) contains their inputs *and* outputs: NT assignments
(sheet 1), the cation/anion table (sheet 2), the receptor-expression matrix (sheet 3), and the
per-connection sign prediction (sheet 5). That lets us separate rule from data cleanly.

**Logic check — the rule is identical.** Running CIRCE's sign rule on Fenyves' *own* receptor-match
booleans (S1 sheet 5) reproduces their per-connection label **3,638 / 3,638 = 100%**. So the engine
logic is exactly Fenyves'; every divergence below is **data**, not rule.

**Output comparison — divergence is expression density, not sign direction.** On the 2,435 connections
both connectomes share and we both make a sign call for, raw agreement is only **29.1%** — but that is
category reshuffling, not sign error:

- When **both make a definite (+/−) call, they agree on direction 87.5%** of the time (311 such pairs).
- The disagreements are dominated by *complex/unpredicted* reshuffling: we call **complex** where
  Fenyves calls a clean sign (562 excitatory + 281 inhibitory), and we make a definite or complex call
  where Fenyves had **no prediction** (298 + 266 + 202). Current CeNGEN threshold-4 simply detects far
  more receptor expression than Fenyves' 2020 curated matrix, which *raises* coverage (fewer "no pred":
  theirs 1,422/3,638 = 39%) *and* inflates complex.
- **Attribution:** of 1,727 disagreements, **1,515 (88%) are expression-driven** and only **212 (12%)
  are NT-source-driven** — confirming the data-vintage axis quantitatively. (Fenyves' own
  per-connection balance: + 1,314 / − 425 / complex 477 / no pred 1,422; definite E:I = 3.09.)

So the engine is Fenyves' engine; feeding it today's denser CeNGEN is what moves the numbers, in the
direction the earlier results already showed (more complex, more inhibitory glutamate calls).

## Result 5 — threshold sensitivity: the GluCl over-call is irreducible, not a tunable artifact

The layer uses CeNGEN's **threshold 4** matrix — CeNGEN's *most stringent* (fewest genes called
expressed). CeNGEN publishes four nested binary matrices (1 liberal → 4 stringent;
expr(t4) ⊆ expr(t3) ⊆ expr(t2) ⊆ expr(t1), **verified** here). The obvious question Result 2/3
raises: does a different threshold tame the broad `avr-14`/`glc-4` expression driving the
inhibitory over-call? Since threshold 4 is already the floor, the only directions available are
*less* stringent. Reclassifying the same 4,294 in-scope hermaphrodite chemical connections at each
threshold (swapping **only** the postsynaptic expression) gives
(`threshold_sensitivity.py` → `threshold_sensitivity_results.json`):

| CeNGEN threshold | expr edges | raw exc/inh/cpx/unp | def % | raw E:I | resolved E:I | glu exc/inh/cpx | **glu E:I** | `avr-14` cells | `glc-4` cells |
|---|---|---|---|---|---|---|---|---|---|
| 1 liberal | 6,086 | 55 / 117 / 3,021 / 1,101 | 4.0% | 0.47 | 5.56 | 2 / 33 / 1,213 | **0.06** | 291 | 168 |
| 2 medium | 4,727 | 128 / 239 / 2,812 / 1,115 | 8.5% | 0.54 | 3.24 | 9 / 148 / 1,091 | **0.06** | 274 | 148 |
| 3 conservative | 3,445 | 491 / 404 / 2,205 / 1,194 | 20.8% | 1.22 | 3.25 | 96 / 312 / 799 | **0.31** | 210 | 110 |
| **4 stringent (shipped)** | 2,709 | 704 / 452 / 1,842 / 1,296 | 26.9% | 1.56 | 3.17 | 147 / 340 / 654 | **0.43** | 170 | 86 |

Every over-call metric is **monotonically best at threshold 4** and worsens as the threshold
loosens: the GluCls spread (`avr-14` 170 → 291 cells, `glc-4` 86 → 168), glutamate E:I collapses
toward zero (0.43 → 0.06), complex inflates (42.9% → 70.4%) and raw definite coverage craters
(26.9% → 4.0%). So the over-call is **not a tunable artifact** — it is intrinsic to how broadly
CeNGEN's single-cell data detect these glutamate-gated chloride channels, and it is already as small
as CeNGEN allows. There is no cut more stringent than threshold 4, so the layer cannot tune it away;
the shipped choice of threshold 4 is the right (most conservative) operating point, vindicated.

The lever that *does* help is **complex resolution, not threshold**: the receptor-ratio-resolved
E:I stays ≈3.2 (t1's 5.56 is an inflation artifact of near-universal expression) and the
resolved reality-check agreement is flat-to-slightly-higher at looser thresholds (64.4% → 72.2%,
but only because ratio resolution leans on the cation/anion *balance* in denser data while raw
definite coverage is destroyed). This confirms increment 4's conclusion from the other direction:
**how complex is handled dominates the threshold choice.** (Raw reality-check agreement swings
41–50% across thresholds but on 8–55 overlap pairs — too few to read into.)

## Result 6 — per-synapse reconciliation: the counting unit is not the gap

Results 1 and 4 compare **per connection**; Fenyves' headline is **per synapse** (20,589 synapses).
This weights each connection by its synapse count (the connectome `weight` = Cook's aggregated
synapse number) and re-tallies per synapse, restricted to the **neuron→neuron** scope Fenyves
scored (`per_synapse_reconciliation.py` → `per_synapse_reconciliation_results.json`).

First, the scope lines up: our neuron→neuron chemical total is **3,707 connections / 20,905
synapses**, within ~2% of Fenyves' **3,638 / 20,589** — confirming `weight` is a synapse count and
that the muscle NMJs (1,051 conns / 6,193 synapses) really are a separate extension, not overlap.

| view (neuron→neuron) | exc | inh | complex | unknown | unpred | **E:I** | predicted incl-complex |
|---|---|---|---|---|---|---|---|
| ours, per **connection** | 704 | 452 | 1,842 | — | 709 | 1.56 | 80.9% |
| ours, per **synapse** (raw) | 3,061 | 2,260 | 12,921 | — | 2,663 | **1.35** | 87.3% |
| ours, per **synapse** (resolved) | 12,714 | 3,991 | — | 1,537 | 2,663 | **3.19** | 79.9% |
| Fenyves 2020, per **synapse** | 9,070 | 2,580 | 3,413 | — | 5,526 | **3.52** | 73.2% |

The counting unit is **not** the source of the raw E:I gap: weighting per synapse moves raw E:I the
*wrong* way (1.56 → **1.35**), because the strongest (high-synapse-count) edges are
disproportionately **complex** — complex is 42.9% of connections but **61.8% of synapses**
(12,921/20,905). So per synapse the complex-handling convention matters *more*, not less. Once
complex is receptor-ratio-resolved, per-synapse **E:I = 3.19 lands beside Fenyves' 3.52**, now in his
counting unit *and* scope; our higher absolute counts (and lower unpredicted: 2,663 vs 5,526) are the
denser-CeNGEN coverage of Result 4, not a sign-direction difference. This is the cleanest
apples-to-apples statement of the reconciliation: same connectome, same neuron→neuron scope
(~20,900 synapses), same per-synapse unit, same complex resolution → **E:I 3.19 vs 3.52.**

## Hardege 2023 — receptor correction + a quantitative cross-check

**Hardege et al. 2023** (*J Neurosci* 43:1111, 10.1523/JNEUROSCI.1516-22.2022) deorphanize a family of
acetylcholine/choline-gated LGICs and build their *own* predicted synaptic-polarity map, and they
explicitly flag that earlier predictions (naming **Fenyves 2020**) rest on *"incomplete or incorrect
ligand assignment for many LGICs."* Two consequences for this layer:

**(1) Catalog correction (shipped).** Three LGICs Fenyves listed as GABA receptors are reassigned in
`data/cengen-ionotropic-receptors/` (details in its MANIFEST): `ggr-1`/`lgc-57` and `ggr-2`/`lgc-58`
are **choline/ACh-gated anion** channels, not GABA (Hardege 2023); `ggr-3`/`lgc-56` is a **monoamine**
receptor, not GABA (Morud 2021). Hardege independently **confirms** our ACC-group ACh-anion calls
(`acc-4`, `lgc-47/48/49`). All three corrected channels are **excluded from the wired-sign layer**
(see point 2 for why), so the only net change vs Fenyves' catalog is that the demonstrably-wrong GABA
votes drop: **13 GABA connections move inhibitory→unpredicted** (raw E:I 1.51→1.56). The ACh and
glutamate sign distributions are byte-identical to the uncorrected Fenyves set.

**(2) Localization says these channels are extra-synaptic — so they do not set wired synaptic sign.**
Hardege GFP-tagged the LGC-57 subgroup and found `lgc-57`/`lgc-58`/`lgc-40` show **diffuse** protein
expression that *"may be indicative of an extrasynaptic role"* and does not correlate with cholinergic
synapse number, whereas only `lgc-39`/`lgc-46` localize in **puncta**. Their preferred agonist is
**choline** — the hydrolysis product left behind at cholinergic synapses — which Hardege proposes
*"may function as a neuromodulator."* An extra-synaptic, ambient-choline-gated Cl⁻ channel provides a
**tonic inhibitory tone / gain control** over the whole cell; it is **not** the postsynaptic receptor
that determines the sign of any particular wired synapse. Counting it toward a wired synapse's sign is
a category error — it would mislabel a nAChR-mediated excitatory synapse (e.g. the textbook AVA→VA/DA
command synapses) as "complex" using a receptor that isn't at the contact. So these channels are
treated like Fenyves' already-excluded presynaptic `acc-4`/`lgc-46`: `excluded`, with the provenance
fix retained. (Confidence: Hardege's localization is *suggestive*, not definitive, and their own
prediction model did count these channels; for a wired-synapse-sign layer the asymmetry favors
excluding — including an extra-synaptic receptor actively mis-signs real synapses, while excluding it
costs only a possibly-extra-synaptic inhibitory vote.) Their genuine inhibitory contribution is a
**volume-transmission** signal that, if modeled, belongs in an extra-synaptic layer (an analog of the
monoamine connectome), not here.

**(3) The quantitative headline is reproduced in the resolved view.** Hardege does not call a synapse
"complex" for merely co-expressing an anion channel; he *"summed expression of inhibitory and
excitatory ionotropic receptors… and assigned synapse polarity based on the most prevalent
receptors,"* concluding *"the majority of acetylcholine and glutamate synapses are excitatory, and
most GABAergic synapses are inhibitory, though this varied significantly for individual connections."*
That is CIRCE's **receptor-ratio-resolved** lens: under it E:I is **3.17** (between Szilágyi's 2.81 and
Fenyves' 3.52), ACh is majority-excitatory and GABA majority-inhibitory — the same headline. Hardege's
own binary analysis also finds **60% of neural classes co-express excitatory and inhibitory ACh
channels** (30% glutamate, 10% GABA), the anatomical basis for CIRCE's large raw-complex ACh set;
excluding the extra-synaptic channels (point 2) means much of that co-expression is *extra-synaptic*,
so the wired cholinergic synapses are cleaner-excitatory than the raw binary count alone implies.

*Not reproduced:* Hardege's specific per-class ratios (e.g. AVA ACh 1.3× inhibitory) use summed
*expression magnitude* plus his fuller deorphanized anion set; CeNGEN threshold-4 gives CIRCE only
*binary* calls over Fenyves' receptor set, so absolute ratios differ — a data-completeness gap, not a
contradiction. The remaining newly-deorphanized channels are **not** adopted: `lgc-43`/`lgc-45` stay
orphans (no ligand), `lgc-39` is polymodal (ACh + octopamine/tyramine, amine-dominant) and would
belong in the monoamine layer if anywhere, and `lgc-40` is already in that layer — none fit the
single-transmitter wired-sign model.

## Result 7 — the male signed connectome (a prediction, with an internal cross-check)

The same engine, run on the male connectome (`cook_2019_male`) × **male** ionotropic-receptor
expression (Morillo 2025 mmc12, prevalence-matched cutoff) with presynaptic NT refined by Wang 2024's
**male** dimorphic calls (`male_signed_connectome.py` → `male_results.json`). There is **no measured
or published male signed connectome to validate against** (Fenyves/Szilágyi are hermaphrodite-only),
so this characterizes the prediction and cross-checks it internally rather than validating it. Engine
self-consistency holds: the recomputed label matches the stored sign on all **3,600/3,600** in-scope
male chemical connections. (NMJs onto body-wall muscle are excluded here and signed on the curated
male muscle substrate — Result 8 — exactly as the hermaphrodite neuron pass excludes them; this pass
is male neuron→neuron + other non-muscle targets.)

| view (cook_2019_male) | exc | inh | complex | unknown | unpred | **E:I** | definite |
|---|---|---|---|---|---|---|---|
| raw | 229 | 255 | 700 | — | 2,416 | **0.90** | 13.4% |
| receptor-ratio-resolved | 512 | 446 | — | 226 | 2,416 | **1.15** | 26.6% |

**Definite coverage is far lower than the hermaphrodite layer (26.6% resolved vs ≈85%), and that is a
data-coverage limit, not biology.** Decomposing the 2,416 `unpredicted`: **2,274 (94%) are synapses
onto a postsynaptic cell with *no* male receptor data at all** — the Morillo coverage gap (1,017 onto
sex-shared neurons, 1,257 onto male-specific neurons; 254 distinct postsynaptic cells uncovered).
Only **142** are a genuine biological silence (post is measured but expresses no receptor for the
presynaptic transmitter). Morillo's male atlas resolves receptor expression for far fewer cells than
CeNGEN (167 vs 290), and many male-specific neurons are in merged/undecodable clusters — so most male
synapses simply have no postsynaptic substrate to score yet, pending a denser male receptor atlas.

**Internal cross-check — male vs hermaphrodite, shared neurons.** For (pre,post) pairs present in
*both* signed connectomes where *both* make a definite call, the two sexes agree on **direction 88.9%
of the time (raw; n=90), 70.3% resolved**. Where the prediction has the data in both sexes, it is
consistent. Of the 873 raw disagreements across all shared pairs, **843 are expression-substrate
differences** (Morillo male snRNA vs CeNGEN herm scRNA) and only **30 are presynaptic NT dimorphisms**
(Wang male vs herm) — i.e. the two sexes' predictions differ overwhelmingly because the *expression
assay* differs, not because the wiring/NT biology flips. That is the expected signature and a sanity
check that the male substrate is behaving like a substrate swap, not introducing sign errors.

**Matched-set E:I — the headline sex difference is a coverage artifact, not biology.** The
full-connectome E:I values (male 0.90 vs hermaphrodite 1.56 raw) are computed over *different*
connection sets, so they cannot be compared directly. Restricting both sexes to the **same**
connections removes that confound, in two nested sets:

| set (same connections, each sex's own substrate) | n | male E:I | herm E:I |
|---|---|---|---|
| scored in-scope in both sexes (raw) | 1,391 | 0.60 | 1.60 |
| scored in both (receptor-ratio-resolved) | 1,391 | 1.02 | 3.51 |
| **both make a definite raw call** | **90** | **1.37** | **1.37** |

"Scored in both" still leaves the male sparser *on the very same connections* — **737 `unpredicted`
vs the hermaphrodite's 101** over the identical 1,391 pairs — because Morillo lacks receptor data for
many postsynaptic cells CeNGEN covers, so that row is still coverage-confounded. The clean read is the
**both-definite set: male E:I 1.37 = hermaphrodite E:I 1.37, identical** (52 excitatory / 38
inhibitory each; 88.9% pairwise agreement with the 10 disagreements split symmetrically 5–5). So where
*both* substrates have the data to make a definite call, the sexes' sign balance is the same — the
apparent male "inhibitory shift" in the headline is entirely the male coverage gap, **not** a
biological difference in excitation/inhibition between the sexes.

**Caveats carry over, plus one.** The glutamatergic over-call persists (male glutamate 124 inh / 39
exc / 375 complex — trust ACh/GABA, treat glutamate as low-confidence); and the male substrate adds a
platform caveat (snRNA nucleus-level vs CeNGEN whole-cell) on top of being an unvalidated prediction.
**Bottom line for the male layer: where both substrates have the data the male and hermaphrodite
predictions are the same (identical E:I on the matched both-definite set), so the layer is sound; but
coverage is low and the headline male E:I is a coverage artifact, not a biological number. The gating
limitation is the male receptor atlas, not the engine.**

## Result 8 — body-wall muscle NMJ sign (Part D increment 1, #116)

CeNGEN/Morillo profile neurons only, so every neuromuscular junction had an unmeasured postsynaptic
cell and fell to `unpredicted` — **1,000 of the Cook-herm layer's 1,296 `unpredicted` synapses were
NMJs onto body-wall muscle**, the single biggest coverage hole. Part D increment 1 supplies the
missing substrate from a **curated** body-wall-muscle receptor set (the one non-neuronal receptor
complement with a textbook ground truth: L-AChR `unc-38`/`unc-63`/`unc-29`/`lev-8` + N-AChR `acr-16`,
ACh-cation; GABA-A `unc-49`, anion — `data/muscle-ionotropic-receptors`) and runs the *same* engine,
writing a separate `fenyves_derived_synapse_sign_muscle` dataset. The neuron pass excludes muscle
posts, so each NMJ gets exactly one substrate-appropriate prediction.

Result — the textbook reciprocal innervation falls straight out (all non-dauer NMJs):

| | excitatory | inhibitory | complex | unpredicted |
|---|---|---|---|---|
| body-wall muscle NMJs (hermaphrodite) | 1,768 | 296 | 0 | 572 |
| body-wall muscle NMJs (male) | 713 | 127 | 14 | 229 |

- **Cholinergic motor neurons → excitatory, GABAergic → inhibitory**: on `cook_2019_hermaphrodite`,
  the 1,000 former-`unpredicted` muscle NMJs become **739 excitatory / 145 inhibitory / 116
  unpredicted** (DA/DB/VA/VB → excitatory, DD/VD → inhibitory, spot-checked).
- **Zero complex, by construction**: body-wall muscle expresses no ACh-gated anion channel, so
  cholinergic drive is cleanly excitatory.
- **Glutamatergic → `unpredicted` (the 572)**: body-wall muscle carries no glutamate-gated channel
  (`avr-15`/`glc-2` are pharyngeal), so glutamatergic NMJs are left unpredicted — deliberately
  conservative, and it keeps the GluCl over-call (Result 2) out of the muscle layer. The `unpredicted`
  remainder is glutamatergic BWM input + non-body-wall muscle (pharyngeal/vulval/enteric) with no
  curated substrate yet.

- **Male NMJs (the follow-on, now built)**: the same sex-neutral curated substrate applied to the
  male connectome with male presynaptic NT signs **713 excitatory / 127 inhibitory / 229
  unpredicted** — and, unlike the hermaphrodite, **14 `complex`**: male neurons that gain GABA
  co-transmission (Wang 2024 male dimorphic calls) onto body-wall muscle match both an ACh-cation and
  the `unc-49` GABA-anion receptor. This also relocated the male neuron layer's muscle NMJs out of its
  `unpredicted` bucket (Result 7: 3,499 → 2,416), exactly as the hermaphrodite side did.

This is the **self-validating** increment: unlike the neuron atlases there is no non-neuronal
expression ground truth to calibrate a cutoff against, so increment 1 uses the curated (not
atlas-derived) receptor set as the anchor. That curated set has since been **independently
corroborated** against an atlas-derived BWM substrate (Kaletsky 2018: 6/6 receptors detected, 95.7%
of NMJs identically signed — `analysis/partd_muscle_substrate_crosscheck/`). The remaining follow-on
is the other muscle classes (pharyngeal/vulval/enteric; see
`docs/proposals/part-d-end-organ-signaling.md`).

## Bottom line

- The **engine is Fenyves' engine** — running our rule on Fenyves' own data reproduces their
  per-connection labels **100%** (3,638/3,638), and the analysis is self-consistent with the shipped
  build (3,294/3,294). Under the published complex-resolution it **reproduces the hermaphrodite
  polarity balance** (E:I ≈ 3.2; resolved over the clean neuron→neuron scope). The raw divergence is a counting/convention +
  expression-density effect (88% of connection-level disagreements are expression-driven, 12% NT),
  not a bug — and **not a counting-unit artifact either**: per synapse, in Fenyves' own scope, the
  resolved E:I is 3.19 vs his 3.52 (Result 6).
- **Trust ACh and GABA sign predictions; treat glutamatergic predictions as low-confidence**, because
  threshold-4 over-calls the inhibitory GluCls — a limitation the functional reality check exposes
  independently of Fenyves, and one that **no CeNGEN threshold removes** (Result 5: threshold 4 is
  already the most stringent, hence the least over-called, cut available).
- CIRCE keeps the stored sign **raw** (complex unset); the receptor-ratio-resolved labels are provided
  here as a derived view, not written back to the KG.

## Beyond this analysis

All increment-4 follow-ons are done (Results 5 and 6); the **male signed connectome**
(`cook_2019_male` × male ionotropic receptor expression; issue #110) is built and characterized here
(Result 7); and **Part D increment 1** adds the hermaphrodite **body-wall-muscle NMJ** layer (Result
8, issue #116), closing Part C's biggest coverage hole with a curated muscle substrate. The curated
BWM substrate has since been independently cross-checked against the Kaletsky 2018 atlas (6/6
receptors corroborated, 95.7% of NMJs identically signed — `analysis/partd_muscle_substrate_crosscheck/`),
and the **male** body-wall-muscle NMJ layer is now built too (Result 8). Its gating limitations are
now downstream substrates, not the engine: a **denser male receptor atlas** (Morillo 2025 covers far
fewer cells than CeNGEN — 94% of the male neuron-layer `unpredicted` is that coverage gap) and the
**other muscle classes** (pharyngeal/vulval/enteric). See
`docs/proposals/part-d-end-organ-signaling.md` for the Part D roadmap.
