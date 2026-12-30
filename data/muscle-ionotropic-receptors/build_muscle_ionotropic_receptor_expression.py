"""Emit per-muscle-cell ionotropic-receptor (LGIC) expression for neuromuscular-junction sign.

The **muscle** substrate for Part C's predicted chemical-synapse sign (Part D, issue #116). CeNGEN
(hermaphrodite) and Morillo (male) profile **neurons only**, so every neuromuscular junction (NMJ)
in the connectome has an unmeasured postsynaptic cell and the Part C sign engine returns
``unpredicted`` for it. This layer supplies the missing postsynaptic receptor expression for the
muscle classes whose ionotropic complement is textbook (individually cloned/validated), so the *same*
engine can sign those NMJs.

Why curated, not atlas-derived
------------------------------
These muscle receptor complements are small, textbook, and individually validated, so they are the
one place a non-neuronal sign prediction has a curated ground truth to stand on -- unlike the neuron
atlases, there is no CeNGEN-style labelled set to calibrate a non-neuronal expression cutoff
against. The curated set (``muscle_receptor_curation.csv``, with primary-literature citations) is the
high-confidence anchor; the body-wall-muscle subset was independently cross-checked against the
Kaletsky 2018 atlas (see ``analysis/partd_muscle_substrate_crosscheck/``).

Muscle classes covered
----------------------
* **Body-wall muscle (BWM)** -- the 95 canonical ``BWM-{DL,DR,VL,VR}NN`` cells (from
  ``../neuron-graph/neurons.json``). Uniform set:
    - **L-AChR** (``unc-38``/``unc-63``/``unc-29``/``lev-8``) + **N-AChR** (``acr-16``): ACh cation.
    - **GABA-A** (``unc-49``): GABA anion.
  No ACh-gated anion and no body-wall GluR -> cholinergic motor neurons **excitatory**, GABAergic
  **inhibitory**, glutamatergic **unpredicted** (conservative; avoids the Part C GluCl over-call).
* **Pharyngeal muscle pm4/pm5** -- the metacorpus (pm4) and isthmus (pm5) muscle cells, the
  well-characterized core of pharyngeal motor control:
    - **EAT-2/EAT-18 nicotinic** (``eat-2``): ACh cation (MC->muscle excitation at the pm4/pm5
      junction; McKay 2004).
    - **GluCl** (``avr-15`` in pm4+pm5; ``glc-2`` in pm4 only): glutamate anion (M3 glutamatergic
      inhibition; Dent 1997, Laughton 1997).
  -> cholinergic **excitatory**, glutamatergic (M3) **inhibitory**, ACh+Glu co-transmitters
  **complex**. Other pharyngeal cells (pm1/2/3/6/7) have no textbook ionotropic complement, so their
  NMJs stay ``unpredicted`` (conservative).
* **Enteric / defecation muscle** -- the GABA-responsive contracting muscles of the defecation motor
  program. GABA is **excitatory** here (the textbook exception), via GABA-gated *cation* channels:
    - ``exp-1`` in intestinal muscle + anal depressor (not sphincter; Beg & Jorgensen 2003).
    - ``lgc-35`` in the sphincter muscle (Jobson 2015).
  -> DVB (GABAergic) -> enteric muscle **excitatory**.

Not covered (follow-ons): vulval/uterine muscle (poorly-characterized ionotropic complement) and the
male-specific sex muscles. Their NMJs stay ``unpredicted``.

Single sources of truth
-----------------------
* **WBGene + transmitter/ion** for each symbol: the audited ionotropic catalog
  (``../cengen-ionotropic-receptors/ionotropic_receptor_genes.csv``) -- the same table the sign
  engine reads. The build **cross-checks** each curated row's transmitter/ion against the catalog and
  aborts on any mismatch or absence (guards against catalog drift).
* **BWM cell names**: ``../neuron-graph/neurons.json`` (``BWM-*``). The pharyngeal/enteric cell names
  are fixed anatomy (WormAtlas nomenclature, matching the connectome's cell inventory) and are listed
  explicitly below -- a curated cell absent from the connectome simply matches no NMJ (harmless), and
  a connectome muscle cell not listed here keeps its NMJs ``unpredicted`` (conservative).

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

#: Fixed-anatomy cell membership for the non-body-wall muscle classes (WormAtlas nomenclature; names
#: match the connectome cell inventory). ``body_wall_muscle`` is resolved dynamically from
#: neurons.json. Each pharyngeal class includes the class-level placeholder cell + its D/VL/VR
#: subdivisions, so NMJs recorded on either are signed.
NON_BWM_CLASS_CELLS: dict[str, list[str]] = {
    # pharyngeal metacorpus (pm4) and isthmus (pm5)
    "pharyngeal_pm4": ["pm4", "pm4D", "pm4VL", "pm4VR"],
    "pharyngeal_pm5": ["pm5", "pm5D", "pm5VL", "pm5VR"],
    # enteric: intestinal muscle + anal depressor (exp-1) and the defecation-muscle aggregate;
    # the sphincter (lgc-35) is a separate class because it does NOT express exp-1 (Beg 2003).
    "enteric_exp1": ["DefecationMuscles", "analdep", "intmuL", "intmuR", "mu_anal"],
    "enteric_sphincter": ["mu_sph"],
}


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


def class_cells(muscle_class: str) -> list[str]:
    """Cell names for one curated muscle class."""
    if muscle_class == "body_wall_muscle":
        return bwm_cells()
    if muscle_class in NON_BWM_CLASS_CELLS:
        return NON_BWM_CLASS_CELLS[muscle_class]
    sys.exit(f"ERROR: unknown muscle_class {muscle_class!r} in {CURATION.name}")


def resolve_rows(
    curation: list[dict[str, str]], catalog: dict[str, dict[str, str]]
) -> list[tuple[str, str, str]]:
    """(cell, symbol, wbgene) for every curated receptor x its class's cells, after cross-checking
    each curated row's transmitter/ion against the audited catalog. Aborts on mismatch/absence."""
    out: set[tuple[str, str, str]] = set()
    for r in curation:
        sym = r["gene_symbol"].strip()
        cat = catalog.get(sym)
        if cat is None:
            sys.exit(f"ERROR: curated receptor {sym!r} is absent from the audited catalog")
        for field in ("transmitter", "ion"):
            if r[field].strip() != cat[field]:
                sys.exit(
                    f"ERROR: {sym} {field} mismatch -- curation={r[field]!r} catalog={cat[field]!r}"
                )
        for cell in class_cells(r["muscle_class"].strip()):
            out.add((cell, sym, cat["wbgene"]))
    return out


def main() -> None:
    catalog = load_catalog()
    curation = load_curation()
    rows = sorted(resolve_rows(curation, catalog))
    with OUT.open("w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["cell", "gene_symbol", "wbgene"])
        w.writerows(rows)
    classes = sorted({r["muscle_class"].strip() for r in curation})
    n_cells = len({c for c, _, _ in rows})
    print(
        f"wrote {OUT.name}: {len(rows)} rows, {n_cells} muscle cells, classes: {', '.join(classes)}"
    )


if __name__ == "__main__":
    main()
