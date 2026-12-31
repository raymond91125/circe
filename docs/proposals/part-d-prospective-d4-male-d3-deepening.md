# Part D — prospective increments: D4 (male end-organ) and D3+ (deepening)

> **Status: SCOPED → BUILDING (2026-12-31).** Deep-literature scoping for the two open Part-D
> threads after D1–D3 shipped (#121, #123, #124, #125). Companion to `part-d-end-organ-signaling.md`.
>
> **Decisions (2026-12-31):** (1) **D4 = curated male monoamine-only** — build edges 1–3 (CP→dgl
> 5-HT, ray→PCB DA, socket→gonad DA); the ACh/Glu transmitter tier is deferred (it re-annotates wired
> Cook-2019 synapses). (2) **D3+ = broader set** — tier-1 five plus second-tier (ASI→URX INS-6,
> head-neurons→intestine IIS, AVA→hyp DBL-1, Wen body→B-MN proprioception). Male *expression-derived*
> layer stays **deferred/blocked**.

Two questions were put on the table: (1) can we build **male end-organ signaling layers**, and
(2) can we **deepen D3** (the curated RTK/TGF-β + mechanosensory layer)? The literature dive answers
both, and the answers are asymmetric: the male *expression-derived* layer is **data-blocked**, but a
male *curated* layer and a D3 deepening are **both tractable now**.

---

## Part 1 — Male end-organ layers

### 1.1 The blocker: no male non-neuronal expression atlas exists

The D2 layers (neuropeptide/monoamine end-organ connectome) are *derived* from a whole-body
expression atlas (Ghaddar 2023, hermaphrodite). To build the male equivalent — signaling to/from the
male-specific end organs (39 sex muscles, gonad, proctodeum, copulatory apparatus, ray support
cells) — we would need per-cell-type expression for those **non-neuronal** male cells. **It does not
exist as of 2026-12:**

| dataset | covers | male non-neuronal? |
|---|---|---|
| Morillo 2025 (Cell Rep, snRNA-seq) | 63,130 male **neuronal** nuclei, 110 clusters | **No** — neurons only; explicitly misses non-neuronal-lineage cells |
| Ghaddar 2023 (Sci Adv, whole-body) | 180 cell types, **hermaphrodite** | No — no males |
| Gao 2024 (Nat Aging, aging atlas) | 241,969 nuclei, **hermaphrodite** | No |
| CeNGEN | **hermaphrodite** neurons | No |
| Kiontke 2024 (bioRxiv) | L4 male tail-tip, **bulk** RNA-seq | No — bulk, hypodermis only |

So any male non-neuronal expression layer would have to either **borrow hermaphrodite homolog
expression** (Ghaddar body-wall muscle → male sex muscle; gonad → male gonad — with large sex
caveats) or be **expression-free and curated from literature**. The borrow is biologically shaky for
the sex-specific muscles and copulatory structures and would be a quiet source of false edges — not
recommended. **The clean path is curation.**

### 1.2 What IS ready: a curated male copulatory-circuit neuromodulatory layer (proposed **D4**)

The male mating circuit is one of the best cell-resolved neuromodulatory circuits in the worm
(Garcia, Emmons, Barr labs). And it is **fully curation-ready in the KG today**: all **149 male-only
cells are already WBbt-grounded** — every source (CP1–6, ray neurons R1–9, spicule circuit
SPC/PCB/PCA/PCC/SPD/SPV, hook HOA/HOB, EF1/2) and every end-organ target (sex muscles, gonad,
proctodeum, ray structural cells). **Zero new cell minting needed** (unlike D3, which minted
hyp7/body_wall_muscle).

Proposed curated edges — all with a named source cell, a named target, a transmitter/receptor, and a
primary citation:

| # | source → target | signal | mechanism | citation |
|---|---|---|---|---|
| 1 | CP1–6 → diagonal muscles (dgl) | 5-HT → SER-1 (excit.) / MOD-1 (inhib.) | serotonergic drive of ventral tail-curl ("turning") | Loer & Kenyon 1993 J Neurosci 13:5407 ✓; Carnell 2005 J Neurosci 25:10671 |
| 2 | ray R5A/R7A/R9A → PCB + spicule muscles | DA → DOP-2/DOP-3 | dopamine brakes the cholinergic spicule-protraction loop | Correa, LeBoeuf & García 2012 PLoS Genet 8:e1003015 |
| 3 | spicule **socket cells** → sperm-release program | dopamine | non-neuronal DA source required for sperm release | LeBoeuf, Correa, Jee & García 2014 eLife 3:e02938 |
| 4 | SPC → spicule protractor muscles | ACh → L-AChR / ACR-16 / GAR-3 | sustained spicule protraction (intromission) | LeBoeuf 2014 eLife; Correa 2012 |
| 5 | PCB/PCC → genital sex muscles | ACh | repeated intromission attempts | LeBoeuf 2014 eLife |
| 6 | SPC → gonad (seminal vesicle) | ACh | triggers sperm movement (release initiation) | LeBoeuf 2014 eLife |
| 7 | PCA → gubernaculum muscle | glutamate | repositions spicules for sperm release | LeBoeuf 2014 eLife |

**Framing / non-duplication.** Cook 2019 male already has the *synaptic wiring* for the cholinergic
edges (4–7) as EM chemical synapses. The curated layer's added value, exactly as in D2c/D3, is the
**modality that EM can't see**: the **monoaminergic** edges (1–3: 5-HT CP→dgl, DA ray→PCB, DA
socket→gonad) plus **transmitter identity** on the circuit. Recommendation: scope D4 as a *curated
male monoamine end-organ* layer (edges 1–3, reusing the existing `monoaminergic` connection type and
a `curated_male_*` dataset), and treat the ACh/Glu transmitter annotations (4–7) as a possible second
tier rather than re-asserting wired synapses. Non-neuronal DA source (edge 3, socket cells) is the
male parallel to D2c's end-organ monoamine targets and the most novel piece.

~3–8 edges, all grounded, mirrors D3's "concrete cell-level, classic papers" rule.

### 1.3 Out of scope for D4 (flagged, not curatable as clean edges)

- **FLP neuropeptides in turning** (Liu, Kim, Li & Barr 2007): receptors + exact target cells
  unresolved — not a clean edge.
- **Octopamine/tyramine → male end organ**: no named source→target edge in the literature — genuine
  gap.
- **Polycystins LOV-1/PKD-2** (Barr & Sternberg 1999, Nature 401:386): a sensory-receptor *property*
  of CEM/RnB/HOB (detecting the mate), not an internal cell→cell edge — curate as a cell annotation
  if ever, not a connection.
- **Male mate-searching** DAF-7/IIS (Hilbert & Kim 2017; Wexler, Miller & Portman 2020 ✓) — see D3+
  below; appetitive/systemic, not end-organ-local.

---

## Part 2 — Deepening D3 (curated RTK/TGF-β + mechanosensory)

D3 shipped a deliberately conservative set (ASI→ASJ IIS; ASI→RIM/RIC DAF-7; VNC→hyp7/intestine
DBL-1; muscle→DVA TRP-4). The dive surfaced a strong second tier of cell-resolved, primary-cited
edges. **All endpoint cells exist at L/R granularity and all ligand/receptor genes are already in the
KG — minimal-to-no minting** (`g1` pharyngeal gland already present; M4 present).

### 2.1 IIS (ILP → DAF-2)

| source → target | ILP → DAF-2 | effect | citation | note |
|---|---|---|---|---|
| URX → RIA | INS-7 (antagonist) | INS-7 from URX antagonizes DAF-2 in RIA; gates aversive olfactory learning | Chen, Hendricks, Cornils, Maier, Alcedo & Zhang 2013 Neuron 77:572 | **top** — both ends cell-resolved |
| ASI → URX | INS-6 | represses *ins-7* in URX, enabling learning | Chen 2013 Neuron 77:572 | pairs with above |
| AIA → ASER | INS-1 → DAF-2c | drives learned salt avoidance (axonal DAF-2c, DAF-16-independent) | Tomioka, Jang & Iino 2022 Commun Biol 5:30 (online 2021) | both ends cell-resolved |
| head neurons → intestine | INS-4/INS-6/DAF-28 | nervous system instructs the intestine's dauer decision | Hung, Wang, Chitturi & Zhen 2014 Development 141:1767 | classic neuron→intestine IIS |

### 2.2 TGF-β DAF-7 / dauer (new sources beyond ASI)

| source → target | ligand → receptor | effect | citation |
|---|---|---|---|
| ASJ → RIM + RIC | DAF-7 → DAF-1/DAF-4 | pathogen metabolites induce *daf-7* in ASJ → lawn avoidance/aerotaxis | Meisel, Panda, Mahanti, Schroeder & Kim 2014 Cell 159:267 |
| ASJ → (male mate-search, systemic) | DAF-7 → DAF-1 | male-specific *daf-7* in ASJ promotes mate-searching | Hilbert & Kim 2017 eLife 6:e21166 |

*ASJ as a DAF-7 source is the clean add (new source, same grounded RIM/RIC targets). The male-search
edge is sexually dimorphic — fold into D4 or mark male-dimorphic.*

### 2.3 TGF-β DBL-1 / BMP (new sources & targets)

| source → target | ligand → receptor | effect | citation | note |
|---|---|---|---|---|
| M4 → g1 gland cells | DBL-1 → SMA-6/DAF-4 | maintains pharyngeal gland morphology (R-Smad-independent) | Ramakrishnan, Ray & Okkema 2014 Dev Biol 390:149 | **top** — cleanest new edge, both ends named |
| AVA → hypodermis | DBL-1 → SMA-6 | AVA-derived DBL-1 gates aversive olfactory learning (SMA-6 in adult hyp) | Zhang & Zhang 2012 PNAS 109:17081 | named source neuron |
| (neuronal, diffuse) → male tail/rays | DBL-1 → SMA-6/DAF-4 | dose-dependent male copulatory/ray patterning | Suzuki et al. 1999 Development 126:241 | male-dimorphic; **source diffuse** → target-side only |

*LON-2 (glypican) and SMA-9 (Schnurri) are cell-autonomous pathway modulators, not source→target
edges — note as modulators, don't add as connections.*

### 2.4 Mechanosensory / proprioceptive (afferent side only)

| source → target | channel | mechanism | citation | note |
|---|---|---|---|---|
| body curvature → B-type MN (DB/VB); AVB↔B | (channel unidentified); gap junction UNC-7/9 | proprioceptive propagation of the undulatory wave | Wen et al. 2012 Neuron 76:750 | classic; **no molecular channel** — model as proprioceptive coupling |
| PVD → PVC/AVA | DEG/ENaC (DEL-1/UNC-8/MEC-10) | dendritic proprioception sets locomotion amplitude/wavelength | Tao et al. 2019 Dev Cell 51:617 | distinct from harsh-touch output |

**⚠ Overlap flag — do NOT add the DVA→NMJ NLP-12→CKR-1 edge (Hu et al. 2011 Neuron 71:92) as a
curated edge.** `nlp-12 → ckr-1/ckr-2` is **already in the derived neuropeptide layer**
(`ripoll_2023_neuropeptide_lr`), so a curated copy would double-count. The DVA *output* arm belongs
to the neuropeptide layer; D3's mechanosensory scope should stay on the **afferent/stretch-sensing**
side (muscle→DVA already shipped; Wen and Tao above).

### 2.5 Recommended D3+ tier-1 (highest-confidence, minimal risk)

The five cleanest, both-ends-grounded, classic-paper edges:
1. **URX → RIA** | INS-7→DAF-2 (antagonist) | Chen 2013 Neuron
2. **AIA → ASER** | INS-1→DAF-2c | Tomioka 2021 Commun Biol
3. **ASJ → RIM/RIC** | DAF-7→DAF-1/DAF-4 | Meisel 2014 Cell (new source)
4. **M4 → g1** | DBL-1→SMA-6/DAF-4 | Ramakrishnan 2014 Dev Biol
5. **PVD → PVC/AVA** | DEG/ENaC proprioception | Tao 2019 Dev Cell

These reuse D3's exact machinery (pairs + edges + `neuroendocrine`/`mechanosensory` types), add ~5–12
L/R-enumerated edges, and need no new genes and no new cells.

---

## Recommendation summary

- **Male non-neuronal expression layer (D2-style): DEFER** — hard-blocked on a male non-neuronal
  atlas. Keep on the watch-list; revisit if a male whole-body atlas appears.
- **D4 — curated male copulatory monoamine layer: ✅ SHIPPED.** 19 monoaminergic edges
  (`curated_male_monoamine`): CP1–6 → diagonal muscle (5-HT→SER-1), ray R5A/R7A/R9A → PCB
  (DA→DOP-2/DOP-3), spicule socket cell → gonad (DA, sperm release). Two male end-organ cells minted
  (diagonal_muscle WBbt:0005815, spicule_socket WBbt:0005309). `analysis/partd_male_monoamine/`.
- **D3+ — deepen the curated layer: ✅ SHIPPED (#126).** +45 edges; see
  `analysis/partd_growth_factor_tgfb/`.

### Citation verification status
Verified live this session: Loer & Kenyon 1993; Wexler, Miller & Portman 2020; and (by the dive)
Morillo 2025, Ghaddar 2023, Gao 2024, Correa 2012, LeBoeuf 2014, Carnell 2005, Chen 2013, Meisel
2014, Hilbert & Kim 2017, Ramakrishnan 2014, Zhang & Zhang 2012, Wen 2012, Tao 2019, Hu 2011,
Barrios 2012. **Re-check exact volume/page against PubMed before committing any edge:** Tomioka 2021
(Commun Biol 4:304), Chen & Baugh 2014 (Dev Biol 394), Albeg 2011 (Mol Cell Neurosci 46), Hu 2011
(Neuron 71). No citation was invented; flagged items are real papers whose bibliographic fields need
a one-line confirm per the WBGene/citation-grounding discipline.
