"""Cross-check the curated body-wall-muscle (BWM) ionotropic-receptor substrate (Part D,
increment 1) against an independent adult single-tissue transcriptome (Kaletsky et al. 2018).

Part D increment 1 signs neuromuscular junctions onto body-wall muscle using a *curated* BWM
receptor set (`data/muscle-ionotropic-receptors/`): the textbook L-AChR + N-AChR + UNC-49
complement. That set is a hand-curated anchor, not a measurement. This analysis asks whether an
independent, genome-wide, adult, FACS-sorted **body-wall-muscle** transcriptome
(Kaletsky 2018 `myo-3::GFP`-sorted muscle; `data/kaletsky-2018-tissue-expression/`) agrees with it,
on two axes:

  1. SENSITIVITY  -- are all six curated receptors actually detected as expressed in muscle?
                     (a curated receptor the atlas calls absent would be a red flag for the curation)
  2. SIGN OUTCOME -- if we instead derive the BWM receptor set *from the atlas* (every ionotropic
                     catalog gene Kaletsky calls expressed in muscle) and run it through the SAME
                     Part C sign engine, does it reproduce the curated textbook result
                     (ACh -> excitatory, GABA -> inhibitory, glutamate -> unpredicted), or does the
                     broader atlas set introduce sign-changing receptors (an ACh-anion channel -> ACh
                     becomes `complex`; a glutamate receptor -> glutamate becomes signed; a
                     GABA-cation channel -> GABA becomes `complex`)?

Method notes (CLAUDE.md analysis conventions):
  * Binarization = Kaletsky's own published "expressed" call (S1 Table: >=1 CPM in >=5 samples),
    taken as muscle-sheet UNION ubiquitous-sheet (a ubiquitously expressed gene is by definition
    expressed in muscle). This is a *detection* threshold -- the right one for a receptor-PRESENCE
    question. The stricter "tissue-enriched" call (S8 Table: logRPKM>5 + DE) is also reported, but it
    is a specificity filter, not a presence filter -- moderately expressed receptors are not expected
    to clear it, so it is a floor, not the headline.
  * The receptor universe and the cation/anion polarity are the project's audited ionotropic catalog
    (`data/cengen-ionotropic-receptors/ionotropic_receptor_genes.csv`) -- the exact table the sign
    engine uses. The sign engine's own `excluded` flag (presynaptic / extrasynaptic / reassigned)
    is honoured: an excluded receptor expressed in muscle is reported but is not a postsynaptic sign
    determinant, exactly as in the build.
  * The sign outcome is computed by calling the real engine (`classify_sign`), not a reimplementation.

Deterministic: output is sorted; no randomness; independent of PYTHONHASHSEED.

Run:
    uv run python -I analysis/partd_muscle_substrate_crosscheck/crosscheck.py
"""

from __future__ import annotations

import json
from pathlib import Path

from openpyxl import load_workbook

from celegans_connectome_kg.ingest.synapse_sign import (
    classify_sign,
    decode_fast_transmitters,
    read_receptor_catalog,
)

ROOT = Path(__file__).resolve().parents[2]
CATALOG = ROOT / "data/cengen-ionotropic-receptors/ionotropic_receptor_genes.csv"
BUILT_SUBSTRATE = (
    ROOT / "data/muscle-ionotropic-receptors/muscle_ionotropic_receptor_expression.csv"
)
KAL_EXPRESSED = ROOT / "data/kaletsky-2018-tissue-expression/S1_Table_expressed_genes.xlsx"
KAL_ENRICHED = ROOT / "data/kaletsky-2018-tissue-expression/S8_Table_tissue_enriched.xlsx"
CONNECTOME = ROOT / "outputs/connectome.json"  # build artifact (gitignored); run after `cckg build`
WANG = ROOT / "data/wang-neurotransmitter-atlas/sex_neurotransmitters.csv"
PRIMARY = "cook_2019_hermaphrodite"  # same primary dataset the Part C validation uses
OUT = Path(__file__).resolve().parent / "results.json"
OUT_CSV = Path(__file__).resolve().parent / "crosscheck_table.csv"

# Presynaptic fast transmitters whose BWM sign we care about, with the curated textbook expectation.
TRANSMITTERS = ["acetylcholine", "GABA", "glutamate"]


def _wb(gene_id: str) -> str:
    """Normalise a bare 'WBGene...' (Kaletsky) to the catalog's 'WB:WBGene...' key."""
    gid = gene_id.strip()
    return gid if gid.startswith("WB:") else f"WB:{gid}"


def _sheet_wbgenes(path: Path, sheet: str) -> set[str]:
    """Collect the 'WormBase Gene ID' column of one sheet as a set of 'WB:WBGene...' ids."""
    wb = load_workbook(path, read_only=True, data_only=True)
    try:
        ws = wb[sheet]
        rows = ws.iter_rows(values_only=True)
        header = [str(c).strip() if c is not None else "" for c in next(rows)]
        col = header.index("WormBase Gene ID")
        out: set[str] = set()
        for row in rows:
            v = row[col]
            if v:
                out.add(_wb(str(v)))
        return out
    finally:
        wb.close()


def _curated_wbgenes() -> dict[str, str]:
    """{wbgene: symbol} built into the curated BODY-WALL-MUSCLE substrate. The muscle substrate file
    also carries pharyngeal/enteric cells (Part D later increments); this cross-check validates only
    the body-wall-muscle receptor set, since Kaletsky's `myo-3`-sorted sample is body-wall muscle."""
    import csv

    out: dict[str, str] = {}
    with BUILT_SUBSTRATE.open(newline="") as fh:
        for r in csv.DictReader(fh):
            if r["cell"].strip().startswith("BWM-"):
                out[r["wbgene"].strip()] = r["gene_symbol"].strip()
    return out


def _sign_impact(transmitter: str, ion: str, curated_ion_for_t: set[str]) -> str:
    """How would adding a receptor of (transmitter, ion) change the BWM sign for `transmitter`,
    relative to the curated set's polarity for that transmitter?"""
    if not curated_ion_for_t:
        # curated set has no receptor for this transmitter -> currently `unpredicted`; any receptor
        # would now sign it.
        return f"would_sign ({transmitter}->{'excitatory' if ion == 'cation' else 'inhibitory'})"
    if ion in curated_ion_for_t:
        return "none (same polarity as curated)"
    return f"would_make_complex (adds {ion} to curated {'/'.join(sorted(curated_ion_for_t))})"


def main() -> None:
    catalog = read_receptor_catalog(CATALOG)  # {WB:WBGene...: Receptor}
    curated = _curated_wbgenes()  # {WB:WBGene...: symbol}

    muscle_expr = _sheet_wbgenes(KAL_EXPRESSED, "muscle")
    ubiq_expr = _sheet_wbgenes(KAL_EXPRESSED, "ubiquitous")
    expressed = muscle_expr | ubiq_expr  # "expressed in muscle" superset
    enriched = _sheet_wbgenes(KAL_ENRICHED, "muscle")

    # --- per-catalog-gene cross-check table -------------------------------------------------
    table = []
    for wb, rec in sorted(catalog.items(), key=lambda kv: kv[1].symbol):
        table.append(
            {
                "symbol": rec.symbol,
                "wbgene": wb,
                "transmitter": rec.transmitter,
                "ion": rec.ion,
                "excluded": rec.excluded,
                "in_curated_bwm_set": wb in curated,
                "kaletsky_muscle_expressed": wb in expressed,
                "kaletsky_muscle_enriched": wb in enriched,
            }
        )

    # --- axis 1: curated-set sensitivity ----------------------------------------------------
    curated_rows = [
        {
            "symbol": curated[wb],
            "wbgene": wb,
            "transmitter": catalog[wb].transmitter,
            "ion": catalog[wb].ion,
            "kaletsky_muscle_expressed": wb in expressed,
            "kaletsky_muscle_enriched": wb in enriched,
        }
        for wb in sorted(curated, key=lambda w: curated[w])
    ]
    missing = [r["symbol"] for r in curated_rows if not r["kaletsky_muscle_expressed"]]

    # --- axis 2: simulated sign outcome, curated vs atlas-derived substrate ------------------
    # curated polarity per transmitter (from the curated set, excluded genes dropped by the engine's
    # own rule -- but the curated set has no excluded genes).
    curated_ion_by_t: dict[str, set[str]] = {t: set() for t in TRANSMITTERS}
    for wb in curated:
        rec = catalog[wb]
        if not rec.excluded and rec.transmitter in curated_ion_by_t:
            curated_ion_by_t[rec.transmitter].add(rec.ion)

    sign_rows = []
    for t in TRANSMITTERS:
        tset = frozenset({t})
        curated_outcome = classify_sign(tset, set(curated), catalog)[1]
        atlas_outcome = classify_sign(tset, expressed, catalog)[1]
        # which non-excluded catalog receptors for t does the atlas match?
        atlas_matched = sorted(
            catalog[wb].symbol
            for wb in expressed
            if wb in catalog and not catalog[wb].excluded and catalog[wb].transmitter == t
        )
        sign_rows.append(
            {
                "transmitter": t,
                "curated_outcome": curated_outcome,
                "atlas_outcome": atlas_outcome,
                "agree": curated_outcome == atlas_outcome,
                "atlas_matched_receptors": atlas_matched,
            }
        )

    # --- additions: non-excluded catalog receptors the atlas puts in muscle, not in curated --
    additions = []
    for wb, rec in sorted(catalog.items(), key=lambda kv: kv[1].symbol):
        if (
            wb in expressed
            and wb not in curated
            and not rec.excluded
            and rec.transmitter in TRANSMITTERS
        ):
            additions.append(
                {
                    "symbol": rec.symbol,
                    "wbgene": wb,
                    "transmitter": rec.transmitter,
                    "ion": rec.ion,
                    "kaletsky_muscle_enriched": wb in enriched,
                    "sign_impact": _sign_impact(
                        rec.transmitter, rec.ion, curated_ion_by_t[rec.transmitter]
                    ),
                }
            )

    # excluded-but-expressed receptors (reported for transparency; not sign determinants)
    excluded_expressed = sorted(
        {catalog[wb].symbol for wb in expressed if wb in catalog and catalog[wb].excluded}
    )

    # --- axis 3: real-edge impact on the primary connectome ---------------------------------
    # For every chemical NMJ onto body-wall muscle on cook_2019_hermaphrodite, sign it twice -- with
    # the curated substrate and with the atlas-derived substrate -- and cross-tabulate. This turns
    # "the two substrates would differ on glutamate" into "...and that touches N real edges".
    connectome_impact = None
    if CONNECTOME.exists():
        conn = json.loads(CONNECTOME.read_text())
        # NT identity exactly as the build/Part-C validation use it: neuron-graph (nt-curated) + Wang herm.
        nt_by_cell = {c["name"]: str(c.get("neurotransmitter") or "") for c in conn["cells"]}
        for line in WANG.read_text().splitlines()[1:]:
            parts = line.split(",")
            if len(parts) >= 3 and parts[1] == "hermaphrodite":
                nt_by_cell[parts[0]] = parts[2]
        ctype = {c["name"]: str(c.get("cell_type")) for c in conn["cells"]}

        def _short(uri: str) -> str:
            return uri.split("/")[-1].split(".")[0]

        crosstab: dict[tuple[str, str], int] = {}
        differing_glu_pre: set[str] = set()
        n_bwm = 0
        for x in conn["connections"]:
            if x["connection_type"] != "chemical" or _short(x["dataset"]) != PRIMARY:
                continue
            post = _short(x["post"])
            if ctype.get(post) != "muscle" or not post.startswith("BWM-"):
                continue
            pre = _short(x["pre"])
            tx = decode_fast_transmitters(nt_by_cell.get(pre))
            cur = classify_sign(tx, set(curated), catalog)[1]
            atl = classify_sign(tx, expressed, catalog)[1]
            crosstab[(cur, atl)] = crosstab.get((cur, atl), 0) + 1
            n_bwm += 1
            if cur != atl and "glutamate" in tx:
                differing_glu_pre.add(pre)
        n_agree = sum(v for (a, b), v in crosstab.items() if a == b)
        connectome_impact = {
            "primary_dataset": PRIMARY,
            "n_bwm_chemical_nmjs": n_bwm,
            "n_identically_signed": n_agree,
            "pct_identically_signed": round(100 * n_agree / n_bwm, 1) if n_bwm else None,
            "n_differing": n_bwm - n_agree,
            "crosstab_curated_to_atlas": {
                f"curated={a} -> atlas={b}": v for (a, b), v in sorted(crosstab.items())
            },
            "differing_glutamatergic_pre_neurons": sorted(differing_glu_pre),
        }

    results = {
        "meta": {
            "question": "Does an independent adult BWM transcriptome (Kaletsky 2018) agree with the "
            "curated BWM ionotropic-receptor substrate used to sign NMJs in Part D increment 1?",
            "atlas": "Kaletsky et al. 2018, PLoS Genet 14(8):e1007559 (doi:10.1371/journal.pgen.1007559); "
            "FACS myo-3::GFP-sorted adult body-wall muscle; NCBI BioProject PRJNA400796",
            "expressed_call": "S1 Table 'expressed' (>=1 CPM in >=5 samples), muscle-sheet UNION "
            "ubiquitous-sheet",
            "enriched_call": "S8 Table 'tissue-enriched' (logRPKM>5 & DE vs other tissues, FDR<=0.05, "
            "logFC>2) -- specificity floor, not the presence headline",
            "receptor_universe": "data/cengen-ionotropic-receptors/ionotropic_receptor_genes.csv "
            f"({len(catalog)} genes by WBGene)",
            "n_muscle_expressed_genes": len(muscle_expr),
            "n_ubiquitous_genes": len(ubiq_expr),
            "n_expressed_union": len(expressed),
            "muscle_ubiquitous_overlap": len(muscle_expr & ubiq_expr),
            "n_muscle_enriched_genes": len(enriched),
        },
        "axis1_curated_sensitivity": {
            "n_curated": len(curated_rows),
            "n_expressed": sum(r["kaletsky_muscle_expressed"] for r in curated_rows),
            "n_enriched": sum(r["kaletsky_muscle_enriched"] for r in curated_rows),
            "missing_from_atlas_expressed": missing,
            "curated_receptors": curated_rows,
        },
        "axis2_simulated_sign": sign_rows,
        "axis3_connectome_impact": connectome_impact,
        "atlas_additions_non_excluded": additions,
        "excluded_receptors_expressed_in_muscle": excluded_expressed,
        "crosscheck_table": table,
    }

    OUT.write_text(json.dumps(results, indent=2, sort_keys=False) + "\n")

    # flat CSV of the per-gene table (deterministic, sorted by symbol)
    import csv as _csv

    with OUT_CSV.open("w", newline="") as fh:
        w = _csv.DictWriter(
            fh,
            fieldnames=[
                "symbol",
                "wbgene",
                "transmitter",
                "ion",
                "excluded",
                "in_curated_bwm_set",
                "kaletsky_muscle_expressed",
                "kaletsky_muscle_enriched",
            ],
        )
        w.writeheader()
        for row in table:
            w.writerow(row)

    # --- console summary --------------------------------------------------------------------
    m = results["meta"]
    s = results["axis1_curated_sensitivity"]
    print("BWM substrate cross-check vs Kaletsky 2018 (myo-3-sorted adult body-wall muscle)")
    print(
        f"  atlas expressed-in-muscle universe: {m['n_expressed_union']} genes "
        f"(muscle {m['n_muscle_expressed_genes']} + ubiquitous {m['n_ubiquitous_genes']}, "
        f"overlap {m['muscle_ubiquitous_overlap']})"
    )
    print(f"  catalog receptors: {len(catalog)}")
    print()
    print(
        f"AXIS 1 -- curated-set sensitivity: {s['n_expressed']}/{s['n_curated']} curated receptors "
        f"detected as expressed in muscle; enriched {s['n_enriched']}/{s['n_curated']}"
    )
    if missing:
        print(f"    !! MISSING from atlas-expressed: {missing}")
    for r in s["curated_receptors"]:
        flag = "OK " if r["kaletsky_muscle_expressed"] else "!! "
        print(
            f"    {flag}{r['symbol']:7s} {r['transmitter']:13s} {r['ion']:6s} "
            f"expressed={r['kaletsky_muscle_expressed']} enriched={r['kaletsky_muscle_enriched']}"
        )
    print()
    print(
        "AXIS 2 -- simulated BWM sign (curated substrate vs atlas-derived substrate), same engine:"
    )
    for r in sign_rows:
        verdict = "AGREE" if r["agree"] else "DIFFER"
        print(
            f"    {r['transmitter']:13s} curated={r['curated_outcome']:11s} "
            f"atlas={r['atlas_outcome']:11s} [{verdict}]  atlas_receptors={r['atlas_matched_receptors']}"
        )
    print()
    print(
        f"ATLAS ADDITIONS (non-excluded catalog receptors expressed in muscle, not curated): "
        f"{len(additions)}"
    )
    for a in additions:
        print(f"    {a['symbol']:7s} {a['transmitter']:13s} {a['ion']:6s} -> {a['sign_impact']}")
    print()
    print(
        f"excluded (presynaptic/extrasynaptic/reassigned) receptors also expressed in muscle: "
        f"{excluded_expressed}"
    )
    if connectome_impact:
        ci = connectome_impact
        print()
        print(
            f"AXIS 3 -- real-edge impact on {ci['primary_dataset']} "
            f"({ci['n_bwm_chemical_nmjs']} BWM NMJs):"
        )
        print(
            f"    identically signed by both substrates: {ci['n_identically_signed']} "
            f"({ci['pct_identically_signed']}%); differing: {ci['n_differing']}"
        )
        for k, v in ci["crosstab_curated_to_atlas"].items():
            mark = "   " if k.split(" -> ")[0].split("=")[1] == k.split("atlas=")[1] else " * "
            print(f"    {mark}{k}: {v}")
        print(
            f"    glutamatergic pre-neurons driving the difference: "
            f"{ci['differing_glutamatergic_pre_neurons']}"
        )
    else:
        print(
            "\n(axis 3 skipped: outputs/connectome.json not found -- run `uv run cckg build` first)"
        )
    print(f"\nwrote {OUT.relative_to(ROOT)} and {OUT_CSV.relative_to(ROOT)}")


if __name__ == "__main__":
    main()
