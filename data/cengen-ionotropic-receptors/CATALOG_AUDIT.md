# Part C ionotropic receptor catalog — provenance audit

Tracks issue [#107](https://github.com/raymond91125/circe/issues/107). Audits the 62-gene
(64-row) catalog in `ionotropic_receptor_genes.csv` — derived from **Fenyves 2020 S1 Table** —
against current receptor biology, since PR #106 showed the 2020 vintage carries stale entries
(`ggr-1/2/3`). For each gene: confirm **transmitter**, **ion selectivity** (→ sign), and
**localization** (→ whether it votes on wired synaptic sign or is excluded).

## Method

- **WBGene IDs come from the pinned catalog** (WS298), so this audit never resolves symbols→IDs
  (avoids the alias-mis-resolution pitfall); it only fetches evidence for known IDs.
- **Alliance of Genome Resources** automated gene descriptions are the baseline
  (`api/gene/WB:<id>` → `relatedNotes.freeText`).
- **Primary literature (PubMed / experimental deorphanization) is authoritative and overrides the
  automated description where they conflict.** Every DOI/PMID here was fetched and verified this
  audit (NCBI E-utilities / Europe PMC); nothing is cited from memory.

> ⚠️ **Alliance automated descriptions are orthology/GO predictions, not experiments.** Worked
> example: for `lgc-35` Alliance predicts *"GABA-gated chloride"* (anion), but two-electrode
> voltage-clamp shows LGC-35 is **cation-selective** (excitatory) — Jobson 2015
> (10.1523/JNEUROSCI.4557-14.2015). This is the same orthology trap that produced the Fenyves
> `ggr` errors, so a **predicted** row is *not* a confirmation.

## Status legend

- **confirmed-exp** — ligand/ion (and localization where relevant) confirmed by primary experiment.
- **confirmed-excl** — exclusion (presynaptic / extrasynaptic / non-fast-NT) confirmed.
- **settled-family** — cation-vs-anion call is textbook at the family level (nAChR, iGluR, GluCl,
  GABA-A); not individually re-litigated.
- **predicted** — rests on orthology/automated description only; **primary confirmation pending**.

## Headline

**Every gene audited to primary literature CONFIRMS the current catalog assignment.** No CSV change
is warranted; the `ggr` corrections from PR #106 remain the only changes to Fenyves' table. Only
**4 genes stay `predicted`** (genuine functional orphans — an honest outcome, not a gap to fill).

## Findings

**GABA cluster (highest-risk, analogous to the `ggr` errors) — resolved:**
- `lgc-35` + `exp-1` are **confirmed excitatory GABA (cation)** receptors, the only two in the
  worm (Jobson 2015 10.1523/JNEUROSCI.4557-14.2015; Nicholl 2017 10.1111/bph.13736). Alliance
  mis-predicts `lgc-35` as chloride.
- `lgc-36/37/38` remain predicted GABA-anion: Gendrel 2016 (10.7554/eLife.17686) maps them as
  uncharacterized ionotropic GABA receptors (expression only); no ion-selectivity measurement
  exists. The confirmed excitatory family is *only* EXP-1 + LGC-35, so they are not overturned.

**ACh-anion (ACC / acc-1 group) — resolved:**
- `acc-1`, `acc-2`, `acc-3` are **experimentally anion-selective ACh receptors** (Putrenko 2005
  10.1074/jbc.M412644200).
- `lgc-47` forms an **inhibitory ACh-gated Cl channel with ACC-1 in RIM** (Kumar 2024 iScience
  10.1016/j.isci.2024.110776); postsynaptic → correctly **votes**.
- `lgc-49` is an **ACh-gated anion** channel (Hardege 2023: no choline response, chloride reversal
  shift, PAR motif; sensory-neuron expression → votes).
- `lgc-48` stays predicted — a **functional orphan**: Hardege 2023 measured no agonist current for
  LGC-48 alone or with ACC-4; assignment rests on acc-1-group orthology.

**Glutamate:**
- `glc-4` is a **confirmed inhibitory glutamate-gated chloride** channel (Wang 2021 PLoS Genet
  10.1371/journal.pgen.1009295, in AIY; Lamassiaude 2022 Br J Pharmacol 10.1111/bph.15703, oocyte
  reconstitution) — upgrades Fenyves' "predicted".
- The GluCl set (`avr-14`, `glc-1/2/3`) is settled anion; its glutamate inhibitory **over-call**
  is a CeNGEN threshold-4 *expression-breadth* effect, not a ligand/ion error — out of catalog scope.

**Exclusions re-confirmed:** Alliance reports `acc-4` and `lgc-46` *"Located in presynaptic
membrane"* (`lgc-46` ACh-anion also confirmed by Hardege 2023) — presynaptic exclusions stand;
`ggr-1/2/3` handled in PR #106.

## Per-gene table

| gene | CGC | WBGene | catalog tx/ion | excl | status | best evidence (this audit) |
|---|---|---|---|---|---|---|
| `acc-1` | acc-1 | WBGene00010275 | acetylcholine/anion | — | **confirmed-exp** | ACh **anion** — homomeric anion-selective ACh receptor (ACh/arecoline agonists, not nicotine; d-tubocurarine-blocked); Putrenko 2005 J Biol Chem 10.1074/jbc.M412644200. Confirms Fenyves. |
| `acc-2` | acc-2 | WBGene00008280 | acetylcholine/anion | — | **confirmed-exp** | ACh **anion** — homomeric anion-selective ACh receptor; Putrenko 2005 10.1074/jbc.M412644200. Confirms Fenyves. |
| `acc-3` | acc-3 | WBGene00018880 | acetylcholine/anion | — | **confirmed-exp** | ACh **anion** — ACC-3 interacts with ACC-1/ACC-2 anion channels; Putrenko 2005 10.1074/jbc.M412644200. Confirms Fenyves. |
| `exp-1` | exp-1 | WBGene00001373 | GABA/cation | — | **confirmed-exp** | GABA **cation** (excitatory), NMJ; Beg & Jorgensen 2003; Nicholl 2017 10.1111/bph.13736. Fenyves correct. |
| `glc-4` | glc-4 | WBGene00001594 | glutamate/anion | — | **confirmed-exp** | Glu **anion** — conserved inhibitory glutamate-gated chloride channel (with GLC-3) in AIY in vivo (Wang 2021 PLoS Genet 10.1371/journal.pgen.1009295); forms functional GluCls in oocytes (Lamassiaude 2022 Br J Pharmacol 10.1111/bph.15703). Confirms Fenyves 'predicted'. |
| `lgc-35` | lgc-35 | WBGene00012915 | GABA/cation | — | **confirmed-exp** | GABA **cation** (excitatory) — homopentameric cation-selective, GABA-gated; Jobson 2015 J Neurosci 10.1523/JNEUROSCI.4557-14.2015; pharmacology Nicholl 2017 10.1111/bph.13736. Alliance auto-desc predicts *chloride* — WRONG; experiment wins. Genuine excitatory-GABA exception; Fenyves correct. |
| `lgc-47` | lgc-47 | WBGene00009799 | acetylcholine/anion | — | **confirmed-exp** | ACh **anion** (inhibitory) — LGC-47+ACC-1 form an inhibitory ACh-gated Cl channel in RIM (postsynaptic → correctly voting); Kumar 2024 iScience 10.1016/j.isci.2024.110776. acc-1 group, Hardege 2023. |
| `lgc-49` | lgc-49 | WBGene00010741 | acetylcholine/anion | — | **confirmed-exp** | ACh **anion** — ACh-gated (no choline response, unlike LGC-57 group); ion-substitution gives a chloride reversal shift → anion-selective; PAR motif; expressed in sensory neurons (postsynaptic → voting). Hardege 2023 10.1523/JNEUROSCI.1516-22.2022. |
| `acc-4` | acc-4 | WBGene00012099 | acetylcholine/anion | presynaptic | **confirmed-excl** | ACh **anion** (Putrenko 2005 10.1074/jbc.M412644200, interacts w/ ACC-1/2); Alliance: *Located in presynaptic membrane* — presynaptic exclusion stands (Fenyves [3]). |
| `ggr-1` | lgc-57 | WBGene00001586 | acetylcholine/anion | extrasynaptic | **confirmed-excl** | ACh **anion**, extrasynaptic (choline-gated; diffuse GFP) — Hardege 2023, PR #106. GLRA-ortholog. |
| `ggr-2` | lgc-58 | WBGene00001587 | acetylcholine/anion | extrasynaptic | **confirmed-excl** | ACh **anion**, extrasynaptic (choline-gated; diffuse GFP) — Hardege 2023, PR #106. GLRA-ortholog. |
| `ggr-3` | lgc-56 | WBGene00001588 | monoamine/anion | reassigned | **confirmed-excl** | **monoamine** (tyr/dop/oct) — Morud 2021, PR #106; lives in monoamine layer. |
| `lgc-46` | lgc-46 | WBGene00022106 | acetylcholine/anion | presynaptic | **confirmed-excl** | ACh **anion** — ACh dose-response + chloride reversal shift, PAR motif (Hardege 2023); Alliance: *Located in presynaptic membrane* — presynaptic exclusion stands (Fenyves [24]). |
| `acr-1` | lev-1 | WBGene00002974 | acetylcholine/cation | — | **settled-family** | nAChR cation subunit (excitatory) — cys-loop nAChR family; cation not in doubt. Some are orphan/non-functional subunits (sign-irrelevant). |
| `acr-10` | acr-10 | WBGene00000049 | acetylcholine/cation | — | **settled-family** | nAChR cation subunit (excitatory) — cys-loop nAChR family; cation not in doubt. Some are orphan/non-functional subunits (sign-irrelevant). |
| `acr-11` | acr-11 | WBGene00000050 | acetylcholine/cation | — | **settled-family** | nAChR cation subunit (excitatory) — cys-loop nAChR family; cation not in doubt. Some are orphan/non-functional subunits (sign-irrelevant). |
| `acr-12` | acr-12 | WBGene00000051 | acetylcholine/cation | — | **settled-family** | nAChR cation subunit (excitatory) — cys-loop nAChR family; cation not in doubt. Some are orphan/non-functional subunits (sign-irrelevant). |
| `acr-13` | lev-8 | WBGene00002975 | acetylcholine/cation | — | **settled-family** | nAChR cation subunit (excitatory) — cys-loop nAChR family; cation not in doubt. Some are orphan/non-functional subunits (sign-irrelevant). |
| `acr-14` | acr-14 | WBGene00000053 | acetylcholine/cation | — | **settled-family** | nAChR cation subunit (excitatory) — cys-loop nAChR family; cation not in doubt. Some are orphan/non-functional subunits (sign-irrelevant). |
| `acr-15` | acr-15 | WBGene00000054 | acetylcholine/cation | — | **settled-family** | nAChR cation subunit (excitatory) — cys-loop nAChR family; cation not in doubt. Some are orphan/non-functional subunits (sign-irrelevant). |
| `acr-16` | acr-16 | WBGene00000055 | acetylcholine/cation | — | **settled-family** | nAChR cation subunit (excitatory) — cys-loop nAChR family; cation not in doubt. Some are orphan/non-functional subunits (sign-irrelevant). |
| `acr-17` | acr-17 | WBGene00000056 | acetylcholine/cation | — | **settled-family** | nAChR cation subunit (excitatory) — cys-loop nAChR family; cation not in doubt. Some are orphan/non-functional subunits (sign-irrelevant). |
| `acr-18` | acr-18 | WBGene00000057 | acetylcholine/cation | — | **settled-family** | nAChR cation subunit (excitatory) — cys-loop nAChR family; cation not in doubt. Some are orphan/non-functional subunits (sign-irrelevant). |
| `acr-19` | acr-19 | WBGene00000058 | acetylcholine/cation | — | **settled-family** | nAChR cation subunit (excitatory) — cys-loop nAChR family; cation not in doubt. Some are orphan/non-functional subunits (sign-irrelevant). |
| `acr-2` | acr-2 | WBGene00000042 | acetylcholine/cation | — | **settled-family** | nAChR cation subunit (excitatory) — cys-loop nAChR family; cation not in doubt. Some are orphan/non-functional subunits (sign-irrelevant). |
| `acr-20` | acr-20 | WBGene00000059 | acetylcholine/cation | — | **settled-family** | nAChR cation subunit (excitatory) — cys-loop nAChR family; cation not in doubt. Some are orphan/non-functional subunits (sign-irrelevant). |
| `acr-21` | acr-21 | WBGene00000060 | acetylcholine/cation | — | **settled-family** | nAChR cation subunit (excitatory) — cys-loop nAChR family; cation not in doubt. Some are orphan/non-functional subunits (sign-irrelevant). |
| `acr-23` | acr-23 | WBGene00000062 | acetylcholine/cation | — | **settled-family** | nAChR cation subunit (excitatory) — cys-loop nAChR family; cation not in doubt. Some are orphan/non-functional subunits (sign-irrelevant). |
| `acr-25` | acr-25 | WBGene00043066 | acetylcholine/cation | — | **settled-family** | nAChR cation subunit (excitatory) — cys-loop nAChR family; cation not in doubt. Some are orphan/non-functional subunits (sign-irrelevant). |
| `acr-3` | acr-3 | WBGene00000043 | acetylcholine/cation | — | **settled-family** | nAChR cation subunit (excitatory) — cys-loop nAChR family; cation not in doubt. Some are orphan/non-functional subunits (sign-irrelevant). |
| `acr-4` | des-2 | WBGene00000955 | acetylcholine/cation | — | **settled-family** | nAChR cation subunit (excitatory) — cys-loop nAChR family; cation not in doubt. Some are orphan/non-functional subunits (sign-irrelevant). |
| `acr-5` | acr-5 | WBGene00000044 | acetylcholine/cation | — | **settled-family** | nAChR cation subunit (excitatory) — cys-loop nAChR family; cation not in doubt. Some are orphan/non-functional subunits (sign-irrelevant). |
| `acr-6` | acr-6 | WBGene00000045 | acetylcholine/cation | — | **settled-family** | nAChR cation subunit (excitatory) — cys-loop nAChR family; cation not in doubt. Some are orphan/non-functional subunits (sign-irrelevant). |
| `acr-7` | acr-7 | WBGene00000046 | acetylcholine/cation | — | **settled-family** | nAChR cation subunit (excitatory) — cys-loop nAChR family; cation not in doubt. Some are orphan/non-functional subunits (sign-irrelevant). |
| `acr-8` | acr-8 | WBGene00000047 | acetylcholine/cation | — | **settled-family** | nAChR cation subunit (excitatory) — cys-loop nAChR family; cation not in doubt. Some are orphan/non-functional subunits (sign-irrelevant). |
| `acr-9` | acr-9 | WBGene00000048 | acetylcholine/cation | — | **settled-family** | nAChR cation subunit (excitatory) — cys-loop nAChR family; cation not in doubt. Some are orphan/non-functional subunits (sign-irrelevant). |
| `avr-14` | avr-14 | WBGene00000232 | glutamate/anion | — | **settled-family** | glutamate-gated chloride (GluCl) — anion settled (ivermectin targets). NOTE: drives the glutamate inhibitory OVER-CALL, but that is CeNGEN t4 expression breadth, not a ligand/ion error — out of catalog scope. |
| `avr-15` | avr-15 | WBGene00000233 | glutamate/anion | — | **settled-family** | glutamate-gated chloride (GluCl) — anion settled (ivermectin targets). NOTE: drives the glutamate inhibitory OVER-CALL, but that is CeNGEN t4 expression breadth, not a ligand/ion error — out of catalog scope. |
| `deg-3` | deg-3 | WBGene00000951 | acetylcholine/cation | — | **settled-family** | nAChR cation subunit (excitatory) — cys-loop nAChR family; cation not in doubt. Some are orphan/non-functional subunits (sign-irrelevant). |
| `des-2` | des-2 | WBGene00000955 | acetylcholine/cation | — | **settled-family** | nAChR cation subunit (excitatory) — cys-loop nAChR family; cation not in doubt. Some are orphan/non-functional subunits (sign-irrelevant). |
| `eat-2` | eat-2 | WBGene00001133 | acetylcholine/cation | — | **settled-family** | nAChR cation subunit (excitatory) — cys-loop nAChR family; cation not in doubt. Some are orphan/non-functional subunits (sign-irrelevant). |
| `gab-1` | gab-1 | WBGene00001512 | GABA/anion | — | **settled-family** | GABA-A chloride (inhibitory) — settled (unc-49 muscle GABA-A; gab-1). |
| `glc-1` | glc-1 | WBGene00001591 | glutamate/anion | — | **settled-family** | glutamate-gated chloride (GluCl) — anion settled (ivermectin targets). NOTE: drives the glutamate inhibitory OVER-CALL, but that is CeNGEN t4 expression breadth, not a ligand/ion error — out of catalog scope. |
| `glc-2` | glc-2 | WBGene00001592 | glutamate/anion | — | **settled-family** | glutamate-gated chloride (GluCl) — anion settled (ivermectin targets). NOTE: drives the glutamate inhibitory OVER-CALL, but that is CeNGEN t4 expression breadth, not a ligand/ion error — out of catalog scope. |
| `glc-3` | glc-3 | WBGene00001593 | glutamate/anion | — | **settled-family** | glutamate-gated chloride (GluCl) — anion settled (ivermectin targets). NOTE: drives the glutamate inhibitory OVER-CALL, but that is CeNGEN t4 expression breadth, not a ligand/ion error — out of catalog scope. |
| `glr-1` | glr-1 | WBGene00001612 | glutamate/cation | — | **settled-family** | iGluR cation (GLR/NMR, AMPA/NMDA-like) — excitatory; family settled. |
| `glr-2` | glr-2 | WBGene00001613 | glutamate/cation | — | **settled-family** | iGluR cation (GLR/NMR, AMPA/NMDA-like) — excitatory; family settled. |
| `glr-3` | glr-3 | WBGene00001614 | glutamate/cation | — | **settled-family** | iGluR cation (GLR/NMR, AMPA/NMDA-like) — excitatory; family settled. |
| `glr-4` | glr-4 | WBGene00001615 | glutamate/cation | — | **settled-family** | iGluR cation (GLR/NMR, AMPA/NMDA-like) — excitatory; family settled. |
| `glr-5` | glr-5 | WBGene00001616 | glutamate/cation | — | **settled-family** | iGluR cation (GLR/NMR, AMPA/NMDA-like) — excitatory; family settled. |
| `glr-6` | glr-6 | WBGene00001617 | glutamate/cation | — | **settled-family** | iGluR cation (GLR/NMR, AMPA/NMDA-like) — excitatory; family settled. |
| `glr-7` | glr-7 | WBGene00001618 | glutamate/cation | — | **settled-family** | iGluR cation (GLR/NMR, AMPA/NMDA-like) — excitatory; family settled. |
| `glr-8` | glr-8 | WBGene00001619 | glutamate/cation | — | **settled-family** | iGluR cation (GLR/NMR, AMPA/NMDA-like) — excitatory; family settled. |
| `lev-8` | lev-8 | WBGene00002975 | acetylcholine/cation | — | **settled-family** | nAChR cation subunit (excitatory) — cys-loop nAChR family; cation not in doubt. Some are orphan/non-functional subunits (sign-irrelevant). |
| `nmr-1` | nmr-1 | WBGene00003774 | glutamate/cation | — | **settled-family** | iGluR cation (GLR/NMR, AMPA/NMDA-like) — excitatory; family settled. |
| `nmr-2` | nmr-2 | WBGene00003775 | glutamate/cation | — | **settled-family** | iGluR cation (GLR/NMR, AMPA/NMDA-like) — excitatory; family settled. |
| `unc-29` | unc-29 | WBGene00006765 | acetylcholine/cation | — | **settled-family** | nAChR cation subunit (excitatory) — cys-loop nAChR family; cation not in doubt. Some are orphan/non-functional subunits (sign-irrelevant). |
| `unc-38` | unc-38 | WBGene00006774 | acetylcholine/cation | — | **settled-family** | nAChR cation subunit (excitatory) — cys-loop nAChR family; cation not in doubt. Some are orphan/non-functional subunits (sign-irrelevant). |
| `unc-49` | unc-49 | WBGene00006784 | GABA/anion | — | **settled-family** | GABA-A chloride (inhibitory) — settled (unc-49 muscle GABA-A; gab-1). |
| `unc-63` | unc-63 | WBGene00006797 | acetylcholine/cation | — | **settled-family** | nAChR cation subunit (excitatory) — cys-loop nAChR family; cation not in doubt. Some are orphan/non-functional subunits (sign-irrelevant). |
| `lgc-36` | lgc-36 | WBGene00008551 | GABA/anion | — | **predicted** | GABA **anion** — orthology only; Gendrel 2016 (10.7554/eLife.17686) maps it as an uncharacterized ionotropic GABA receptor (expression, not ion-selectivity). No functional deorphanization. Keep; pending. |
| `lgc-37` | lgc-37 | WBGene00013914 | GABA/anion | — | **predicted** | GABA **anion** — orthology only; Gendrel 2016 (10.7554/eLife.17686) expression map only. No functional deorphanization. Keep; pending. |
| `lgc-38` | lgc-38 | WBGene00017389 | GABA/anion | — | **predicted** | GABA **anion** — orthology; Gendrel 2016 (10.7554/eLife.17686) + glial-GABA work (PMID 38447577, 41565681) support GABA, but ion-selectivity unmeasured and glial (CeNGEN=neurons-only). Keep; pending. |
| `lgc-48` | lgc-48 | WBGene00008223 | acetylcholine/anion | — | **predicted** | ACh **anion** (acc-1 group) by orthology — but **functional orphan**: Hardege 2023 got no agonist current for LGC-48 alone or LGC-48+ACC-4. Expressed in ADL only. Ligand/ion unconfirmed; keep by family assignment. |

## Remaining work

- **The 4 `predicted` rows are likely genuine orphans:** `lgc-48` (tested, no current — Hardege),
  `lgc-36`/`lgc-37`/`lgc-38` (no ion-selectivity measurement exists). They are kept at their
  family/orthology assignment; revisit if a future deorphanization appears.
- **Orphan nAChR subunits** (`acr-10/15/20/23/25` etc.): cation by family; note any that are
  non-conducting (sign-irrelevant) — low priority.
- **`lgc-39`** (not in catalog): separate decision on adding to the *monoamine* layer (polymodal
  ACh + octopamine/tyramine; Hardege 2023).
