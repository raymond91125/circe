"""Emit per-muscle-cell ionotropic-receptor (LGIC) expression for the body-wall muscle NMJ.

The **muscle** substrate for Part C's predicted chemical-synapse sign (Part D, increment 1; issue
#116). CeNGEN (hermaphrodite) and Morillo (male) profile **neurons only**, so every neuromuscular
junction (NMJ) in the connectome has an unmeasured postsynaptic cell and the Part C sign engine
returns ``unpredicted`` for it -- ~1,000 of the hermaphrodite layer's ``unpredicted`` synapses are
NMJs onto body-wall muscle. This layer supplies the missing postsynaptic receptor expression for
**body-wall muscle (BWM)** so the *same* engine can sign those NMJs.

Why curated, not atlas-derived (increment 1)
--------------------------------------------
BWM's ionotropic receptor complement is small, textbook, and individually cloned/validated, so it
is the one place a sign prediction has a curated ground truth to stand on -- unlike the neuron
atlases, there is no CeNGEN-style labelled set to calibrate a non-neuronal expression cutoff
against. Increment 1 therefore uses the **curated** receptor set (``muscle_receptor_curation.csv``,
with primary-literature citations) as the high-confidence anchor; an atlas-derived BWM substrate
(Kaletsky 2018 / the Sci Adv whole-body atlas), binarized and cross-validated against this set, is a
deferred follow-on (see ``docs/proposals/part-d-end-organ-signaling.md``).

The curated BWM receptors (all postsynaptic at the NMJ):
  * **L-AChR** (levamisole-sensitive heteromeric nAChR): ``unc-38``, ``unc-63``, ``unc-29``,
    ``lev-8`` -- acetylcholine, **cation** (excitatory). ``lev-1`` is also an L-AChR subunit but is
    absent from the audited ionotropic catalog, so it is omitted here; it does not change the sign
    (the other nAChR cation subunits already make the match cationic).
  * **N-AChR** (homomeric nAChR): ``acr-16`` -- acetylcholine, **cation** (excitatory).
  * **GABA-A**: ``unc-49`` -- GABA, **anion** (inhibitory).
BWM expresses no ACh-gated anion channel and no body-wall glutamate-gated channel, so the engine
yields the textbook reciprocal innervation: cholinergic motor neurons -> **excitatory**, GABAergic
-> **inhibitory**, glutamatergic -> **unpredicted** (no BWM GluR; deliberately conservative, avoids
the Part C GluCl over-call).

Single sources of truth
-----------------------
* **WBGene** for each symbol: the audited ionotropic catalog
  (``../cengen-ionotropic-receptors/ionotropic_receptor_genes.csv``) -- the same table the sign
  engine reads, so a curated gene inherits the catalog's transmitter/ion calls. The build
  **cross-checks** each curated row's transmitter/ion against the catalog and aborts on any mismatch
  (guards against catalog drift). A curated symbol absent from the catalog is a hard error.
* **BWM cell names**: ``../neuron-graph/neurons.json`` (the committed cell inventory; the 95
  canonical body-wall muscles ``BWM-{DL,DR,VL,VR}NN``), filtered to ``BWM-*``.

Output ``muscle_ionotropic_receptor_expression.csv`` (``cell,gene_symbol,wbgene``) is the exact
format of the CeNGEN / Morillo ionotropic layers, so it drops straight into the Part C engine.

    python -I build_muscle_ionotropic_receptor_expression.py
"""

from __future__ import annotations

import csv
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
CATALOG = HERE.parent / "cengen-ionotropic-receptors" / "ionotropic_receptor_genes.csv"
NEURONS_JSON = HERE.parent / "neuron-graph" / "neurons.json"
CURATION = HERE / "muscle_receptor_curation.csv"
OUT = HERE / "muscle_ionotropic_receptor_expression.csv"

#: cell-name prefix of the canonical body-wall muscles (BWM-DL01 .. BWM-VR24).
BWM_PREFIX = "BWM-"


def load_catalog() -> dict[str, dict[str, str]]:
    """symbol -> {wbgene, transmitter, ion} from the audited ionotropic catalog."""
    with CATALOG.open(newline="") as fh:
        return {
            r["symbol"].strip(): {
                "wbgene": r["wbgene"].strip(),
                "transmitter": r["transmitter"].strip(),
                "ion": r["ion"].strip(),
            }
            for r in csv.DictReader(fh)
        }


def load_curation() -> list[dict[str, str]]:
    with CURATION.open(newline="") as fh:
        return [r for r in csv.DictReader(fh) if r.get("gene_symbol", "").strip()]


def bwm_cells() -> list[str]:
    neurons = json.load(NEURONS_JSON.open())
    return sorted(n["name"] for n in neurons if n["name"].startswith(BWM_PREFIX))


def resolve_genes(
    curation: list[dict[str, str]], catalog: dict[str, dict[str, str]]
) -> list[tuple[str, str]]:
    """(symbol, wbgene) for each curated body-wall-muscle receptor, after cross-checking the
    curated transmitter/ion against the audited catalog. Aborts on any mismatch or absence."""
    out: list[tuple[str, str]] = []
    for r in curation:
        if r["muscle_class"].strip() != "body_wall_muscle":
            continue  # increment 1: body-wall muscle only
        sym = r["gene_symbol"].strip()
        cat = catalog.get(sym)
        if cat is None:
            sys.exit(f"ERROR: curated receptor {sym!r} is absent from the audited catalog")
        for field in ("transmitter", "ion"):
            if r[field].strip() != cat[field]:
                sys.exit(
                    f"ERROR: {sym} {field} mismatch -- curation={r[field]!r} catalog={cat[field]!r}"
                )
        out.append((sym, cat["wbgene"]))
    return out


def main() -> None:
    catalog = load_catalog()
    genes = resolve_genes(load_curation(), catalog)
    cells = bwm_cells()
    rows = sorted((cell, sym, wb) for cell in cells for sym, wb in genes)
    with OUT.open("w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["cell", "gene_symbol", "wbgene"])
        w.writerows(rows)
    print(
        f"wrote {OUT.name}: {len(rows)} rows, {len(cells)} body-wall-muscle cells x "
        f"{len(genes)} receptors ({', '.join(s for s, _ in genes)})"
    )


if __name__ == "__main__":
    main()
