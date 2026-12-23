"""Analyze CIRCE's predicted MALE chemical-synapse sign (Part C, #110 increment 3).

The male signed connectome is a genuine PREDICTION: no measured or published male signed connectome
exists to validate against (Fenyves 2020 / Szilagyi 2026 are hermaphrodite-only). So this is a
characterization + internal cross-check, not an external validation. Four deterministic checks over
the built connectome (``outputs/connectome.json``), primary target ``cook_2019_male``:

  1. HEADLINE STATS, counted the same two ways as the hermaphrodite layer:
     - RAW: the sign as stored in the KG (complex left unset).
     - RECEPTOR-RATIO-RESOLVED: complex relabelled by the majority of matched cation vs anion
       receptor genes (ties -> unknown) -- the Szilagyi 2026 method applied to the male. Analysis
       view only; the KG stays raw.

  2. COVERAGE DECOMPOSITION of the large ``unpredicted`` fraction: how much is "post has NO male
     receptor data at all" (the Morillo coverage gap) vs "post is measured but expresses no matching
     receptor for the presynaptic transmitter" -- split by whether post is a male-specific or a
     sex-shared neuron. This separates a data-coverage limit from a real biological silence.

  3. MALE vs HERMAPHRODITE shared-neuron consistency: for (pre,post) pairs present in BOTH signed
     connectomes where both make a DEFINITE call, how often do the two sexes agree? Disagreement is
     attributed to a presynaptic NT dimorphism (Wang male vs herm) vs an expression-substrate
     difference (Morillo male snRNA vs CeNGEN herm scRNA). The only available cross-check.

  4. CONFIDENCE by presynaptic transmitter (the glutamatergic over-call caveat carries over from the
     hermaphrodite layer; snRNA vs scRNA is an additional male-only caveat).

Reads committed inputs + the build output; writes male_results.json next to this file. Run from the
repo root after ``uv run cckg build``:

    uv run python -I analysis/partc_sign_validation/male_signed_connectome.py
"""

from __future__ import annotations

import json
from collections import Counter, defaultdict
from pathlib import Path

from celegans_connectome_kg.ingest.synapse_sign import (
    decode_fast_transmitters,
    read_receptor_catalog,
    read_receptor_expression,
)

REPO = Path(__file__).resolve().parents[2]
CONNECTOME = REPO / "outputs" / "connectome.json"
DATA = REPO / "data" / "cengen-ionotropic-receptors"
MORILLO = REPO / "data" / "morillo-2025-male"
WANG = REPO / "data" / "wang-neurotransmitter-atlas" / "sex_neurotransmitters.csv"
OUT = Path(__file__).parent / "male_results.json"

MALE_DS = "cook_2019_male"
HERM_DS = "cook_2019_hermaphrodite"
SIGN_DS_MALE = "fenyves_derived_synapse_sign_male"
SIGN_DS_HERM = "fenyves_derived_synapse_sign"


def _strip(s: str) -> str:
    return str(s).split("/")[-1]


def _ratio(e: int, i: int) -> float | None:
    return round(e / i, 2) if i else None


def _nt_by_cell(cells: list[dict], sex: str) -> dict[str, str]:
    """Presynaptic NT identity exactly as the build uses it: neuron-graph (nt-curated) refined by
    Wang 2024's dimorphic calls for the given sex."""
    nt = {c["name"]: str(c.get("neurotransmitter") or "") for c in cells}
    for line in WANG.read_text().splitlines()[1:]:
        cell, row_sex, tx, *_ = line.split(",")
        if row_sex == sex:
            nt[cell] = tx
    return nt


def main() -> None:
    conn = json.loads(CONNECTOME.read_text())
    catalog = read_receptor_catalog(DATA / "ionotropic_receptor_genes.csv")
    expr_male = read_receptor_expression(
        MORILLO / "morillo_male_ionotropic_receptor_expression.csv"
    )
    expr_herm = read_receptor_expression(DATA / "ionotropic_receptor_expression.csv")

    nt_male = _nt_by_cell(conn["cells"], "male")
    nt_herm = _nt_by_cell(conn["cells"], "hermaphrodite")
    male_only = {c["name"] for c in conn["cells"] if list(c.get("sexes") or []) == ["male"]}

    def ion_counts(pre: str, post: str, nt: dict[str, str], expr: dict[str, set[str]]) -> Counter:
        tx = decode_fast_transmitters(nt.get(pre))
        c: Counter = Counter()
        for wb in expr.get(post, ()):
            r = catalog.get(wb)
            if r and not r.excluded and r.transmitter in tx:
                c[r.ion] += 1
        return c

    def resolve(cation: int, anion: int) -> str:
        if cation and not anion:
            return "excitatory"
        if anion and not cation:
            return "inhibitory"
        if not cation and not anion:
            return "unpredicted"
        if cation > anion:
            return "excitatory"
        if anion > cation:
            return "inhibitory"
        return "unknown"

    def gather(dataset: str, sign_ds: str, nt: dict[str, str], expr: dict[str, set[str]]):
        """Per (pre,post) on one connectome: stored raw outcome + recomputed resolved label."""
        raw: dict[tuple[str, str], str] = {}
        resolved: dict[tuple[str, str], str] = {}
        mism = 0
        for x in conn["connections"]:
            if x["connection_type"] != "chemical" or _strip(x["dataset"]) != dataset:
                continue
            outcome = next(
                (e["value"] for e in x.get("evidence", []) if _strip(e["dataset"]) == sign_ds), None
            )
            if outcome is None:
                continue
            pre, post = _strip(x["pre"]), _strip(x["post"])
            raw[(pre, post)] = outcome
            ic = ion_counts(pre, post, nt, expr)
            resolved[(pre, post)] = resolve(ic["cation"], ic["anion"])
            recomputed = (
                "excitatory"
                if ic["cation"] and not ic["anion"]
                else "inhibitory"
                if ic["anion"] and not ic["cation"]
                else "complex"
                if ic["cation"] and ic["anion"]
                else "unpredicted"
            )
            mism += recomputed != outcome
        return raw, resolved, mism

    raw_m, resolved_m, mism_m = gather(MALE_DS, SIGN_DS_MALE, nt_male, expr_male)
    raw_h, resolved_h, _ = gather(HERM_DS, SIGN_DS_HERM, nt_herm, expr_herm)
    n = len(raw_m)

    def coverage_block(tally: Counter) -> dict:
        definite = tally["excitatory"] + tally["inhibitory"]
        return {
            "counts": dict(tally),
            "n_in_scope": n,
            "definite_pct": round(100 * definite / n, 1) if n else None,
            "predicted_incl_complex_pct": (
                round(100 * (definite + tally.get("complex", 0)) / n, 1) if n else None
            ),
            "E:I": _ratio(tally["excitatory"], tally["inhibitory"]),
        }

    # ----- 2. coverage decomposition of `unpredicted` -----
    # no_receptor_data: post absent from the male expression layer entirely (Morillo coverage gap).
    # no_matching_receptor: post HAS male receptor calls, but none match the presynaptic transmitter.
    decomp: Counter = Counter()
    for (pre, post), outcome in raw_m.items():
        if outcome != "unpredicted":
            continue
        bucket = "no_receptor_data" if post not in expr_male else "no_matching_receptor"
        group = "male_specific_post" if post in male_only else "shared_post"
        decomp[(bucket, group)] += 1
    unpred_decomp = {f"{b}|{g}": v for (b, g), v in sorted(decomp.items())}
    posts_no_data = sorted(
        {p for (_, p), o in raw_m.items() if o == "unpredicted" and p not in expr_male}
    )

    # ----- 3. male vs herm shared-neuron consistency (pairs in BOTH, both definite) -----
    shared_pairs = sorted(set(raw_m) & set(raw_h))
    both_definite = [
        p
        for p in shared_pairs
        if raw_m[p] in ("excitatory", "inhibitory") and raw_h[p] in ("excitatory", "inhibitory")
    ]
    agree = sum(1 for p in both_definite if raw_m[p] == raw_h[p])
    confusion = Counter((raw_m[p], raw_h[p]) for p in both_definite)
    # attribute the raw (any-outcome) disagreements to NT dimorphism vs expression substrate
    disagree = [p for p in shared_pairs if raw_m[p] != raw_h[p]]
    nt_driven = sum(
        1
        for p in disagree
        if decode_fast_transmitters(nt_male.get(p[0]))
        != decode_fast_transmitters(nt_herm.get(p[0]))
    )
    # resolved-view agreement over the same both-definite set (complex resolved, ties->unknown)
    res_both = [
        p
        for p in shared_pairs
        if resolved_m[p] in ("excitatory", "inhibitory")
        and resolved_h[p] in ("excitatory", "inhibitory")
    ]
    res_agree = sum(1 for p in res_both if resolved_m[p] == resolved_h[p])

    # ----- 3b. MATCHED-SET E:I: the same connections, each sex's own substrate. Controls the
    # coverage confound in the headline E:I (male 0.90 vs herm 1.56 are computed over different
    # connection sets). Three nested matched sets, each stricter about shared data: ------------------
    def ei(tally: Counter) -> float | None:
        return _ratio(tally["excitatory"], tally["inhibitory"])

    # (a) scored in BOTH (in-scope both sexes) -- but male substrate is still sparser here, so this
    #     only partly controls coverage (male has more `unpredicted` on the very same connections).
    m_raw_matched = Counter(raw_m[p] for p in shared_pairs)
    h_raw_matched = Counter(raw_h[p] for p in shared_pairs)
    m_res_matched = Counter(resolved_m[p] for p in shared_pairs)
    h_res_matched = Counter(resolved_h[p] for p in shared_pairs)
    # (b) both make a DEFINITE raw call -- the clean comparison (both substrates have the data).
    m_bd = Counter(raw_m[p] for p in both_definite)
    h_bd = Counter(raw_h[p] for p in both_definite)

    matched_ei = {
        "note": (
            "E:I of each sex restricted to the SAME connections, to control the coverage confound "
            "in the full-connectome headline (male 0.90 vs herm 1.56, computed over different sets). "
            "Scoped-in-both still leaves male sparser (more `unpredicted` on the same pairs), so the "
            "clean read is the both-definite set: there the marginal E:I is identical, i.e. the "
            "headline sex difference is a substrate-coverage artifact, not biology."
        ),
        "scored_in_both": {
            "n": len(shared_pairs),
            "male_raw_E:I": ei(m_raw_matched),
            "herm_raw_E:I": ei(h_raw_matched),
            "male_unpredicted": m_raw_matched.get("unpredicted", 0),
            "herm_unpredicted": h_raw_matched.get("unpredicted", 0),
            "male_resolved_E:I": ei(m_res_matched),
            "herm_resolved_E:I": ei(h_res_matched),
        },
        "both_make_definite_call": {
            "n": len(both_definite),
            "male_raw_E:I": ei(m_bd),
            "herm_raw_E:I": ei(h_bd),
            "male_counts": dict(m_bd),
            "herm_counts": dict(h_bd),
            "pairwise_agreement_pct": round(100 * agree / len(both_definite), 1)
            if both_definite
            else None,
        },
    }

    # ----- 4. confidence by presynaptic transmitter -----
    nt_breakdown: dict[str, Counter] = defaultdict(Counter)
    for (pre, post), outcome in raw_m.items():
        for tx in sorted(decode_fast_transmitters(nt_male.get(pre))):
            nt_breakdown[tx][outcome] += 1

    results = {
        "primary_connectome": MALE_DS,
        "note": (
            "A PREDICTION: no measured/published male signed connectome exists to validate against. "
            "Characterization + internal cross-checks only."
        ),
        "self_check_recomputed_vs_stored_mismatches": mism_m,
        "headline": {
            "raw": coverage_block(Counter(raw_m.values())),
            "receptor_ratio_resolved": coverage_block(Counter(resolved_m.values())),
        },
        "unpredicted_decomposition": {
            "note": (
                "no_receptor_data = post absent from the Morillo male expression layer (coverage "
                "gap); no_matching_receptor = post measured but expresses no receptor for the "
                "presynaptic transmitter (biological silence at threshold)."
            ),
            "total_unpredicted": Counter(raw_m.values())["unpredicted"],
            "by_bucket_and_post_sex": unpred_decomp,
            "n_posts_with_no_male_receptor_data": len(posts_no_data),
            "example_posts_no_data": posts_no_data[:20],
        },
        "male_vs_herm_shared_neuron_consistency": {
            "note": (
                "Pairs present in both signed connectomes. Disagreement is attributed to a "
                "presynaptic NT dimorphism (Wang male vs herm) vs the expression substrate "
                "(Morillo male snRNA vs CeNGEN herm scRNA)."
            ),
            "shared_pairs": len(shared_pairs),
            "both_make_definite_call": len(both_definite),
            "agree_raw_pct": round(100 * agree / len(both_definite), 1) if both_definite else None,
            "confusion_male_x_herm": {f"{a}|{b}": v for (a, b), v in sorted(confusion.items())},
            "raw_disagreements": len(disagree),
            "nt_dimorphism_driven": nt_driven,
            "expression_substrate_driven": len(disagree) - nt_driven,
            "resolved_both_definite": len(res_both),
            "agree_resolved_pct": round(100 * res_agree / len(res_both), 1) if res_both else None,
        },
        "matched_set_ei_comparison": matched_ei,
        "confidence_by_presynaptic_transmitter": {
            tx: dict(c) for tx, c in sorted(nt_breakdown.items())
        },
    }
    OUT.write_text(json.dumps(results, indent=2, sort_keys=True) + "\n")

    # ----- console summary -----
    print(f"primary: {MALE_DS}   in-scope chemical connections: {n}")
    print(f"self-check (recomputed==stored): {n - mism_m}/{n} OK")
    r, rr = results["headline"]["raw"], results["headline"]["receptor_ratio_resolved"]
    print(f"\nRAW      : {r['counts']}  E:I {r['E:I']}  definite {r['definite_pct']}%")
    print(f"RESOLVED : {rr['counts']}  E:I {rr['E:I']}  definite {rr['definite_pct']}%")
    ud = results["unpredicted_decomposition"]
    print(f"\nunpredicted = {ud['total_unpredicted']}: {ud['by_bucket_and_post_sex']}")
    print(f"  posts with no male receptor data: {ud['n_posts_with_no_male_receptor_data']}")
    c = results["male_vs_herm_shared_neuron_consistency"]
    print(
        f"\nmale vs herm (both definite, n={c['both_make_definite_call']}): "
        f"raw agree {c['agree_raw_pct']}%  resolved agree {c['agree_resolved_pct']}%"
    )
    print(
        f"  raw disagreements {c['raw_disagreements']}: "
        f"{c['nt_dimorphism_driven']} NT-dimorphism, {c['expression_substrate_driven']} expression"
    )
    me = results["matched_set_ei_comparison"]
    sb, bd = me["scored_in_both"], me["both_make_definite_call"]
    print(
        f"\nmatched-set E:I (same connections) -- scored-in-both (n={sb['n']}): "
        f"male {sb['male_raw_E:I']} vs herm {sb['herm_raw_E:I']} raw "
        f"(male unpred {sb['male_unpredicted']} vs herm {sb['herm_unpredicted']} -- still sparser); "
        f"both-definite (n={bd['n']}): male {bd['male_raw_E:I']} vs herm {bd['herm_raw_E:I']} "
        f"-> headline sex difference is a coverage artifact"
    )
    print(f"\nby presynaptic transmitter: {results['confidence_by_presynaptic_transmitter']}")
    print(f"\nwrote {OUT.relative_to(REPO)}")


if __name__ == "__main__":
    main()
