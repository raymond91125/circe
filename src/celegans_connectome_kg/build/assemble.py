"""Phase 3 build: assemble the LinkML Connectome from ingest + match.

Orchestrates the earlier stages in-process — ingest the pinned neuron-graph snapshot, match
cell names to WBBT — and instantiates schema-conformant data model objects. Instance ids are
minted as ``cckg:`` CURIEs so the RDF export lands cleanly in the schema namespace.

Sex extension (M5): when Cook et al. 2019 inputs are supplied, the male and hermaphrodite
whole-animal connectomes are folded into the same graph as additional datasets tagged by
``Dataset.sex``. Cook cell names are reconciled to canonical KG names (``cook_name_aliases``);
Cook-only (male-specific / finer-grained) cells are minted and grounded via
``cook_anatomy_curation``. Every cell's ``sexes`` is derived from the sex(es) it is present in.
"""

from __future__ import annotations

import json
from collections import Counter, defaultdict
from dataclasses import dataclass, field, replace
from pathlib import Path
from types import ModuleType

from celegans_connectome_kg.build.datamodel import datamodel
from celegans_connectome_kg.ingest.bhatla_2015 import read_bhatla_i2
from celegans_connectome_kg.ingest.cook_2019 import read_cook
from celegans_connectome_kg.ingest.cook_2020 import read_cook_2020
from celegans_connectome_kg.ingest.neuron_graph import (
    CellRecord,
    ConnectionRecord,
    load_neuron_graph,
)
from celegans_connectome_kg.ingest.monoamine import read_monoamine_network
from celegans_connectome_kg.ingest.neuropeptide import read_neuropeptide_network
from celegans_connectome_kg.ingest.yim_2024_dauer import read_dauer
from celegans_connectome_kg.match.curation import (
    load_atlas_only_cells,
    load_cook_aliases,
    load_curation,
    load_dataset_life_stage,
    load_endpoint_cells,
    load_nt_curation,
)
from celegans_connectome_kg.match.matcher import match_cells
from celegans_connectome_kg.match.wbbt import WBBTIndex

CELL_PREFIX = "cckg:cell/"
DATASET_PREFIX = "cckg:dataset/"
CONN_PREFIX = "cckg:conn/"

#: neuron-graph connection typ name → typ code, for stable connection ids.
_TYPE_CODE = {
    "chemical": "0",
    "gap_junction": "2",
    "functional": "4",
    "neuropeptidergic": "5",
    "monoaminergic": "6",
    "adjacency": "7",
    "neuroendocrine": "8",
    "mechanosensory": "9",
}

#: Redundant neuron-graph datasets dropped at build. `randi_funconn_wildcp` is byte-identical to
#: `randi_funconn_wildty` — the same Randi wild-type functional recording that neuron-graph loads
#: twice (into its "complete" and "head" database collections). Keeping both would double-count
#: every wild-type functional weight in KG aggregates, so we keep one (`wildty`). The pinned
#: source snapshot still contains both; this is a build-time de-duplication.
_REDUNDANT_NG_DATASETS = frozenset({"randi_funconn_wildcp"})

_HERMAPHRODITE = "hermaphrodite"
_MALE = "male"

#: neuron-graph endpoint name normalization. G1/G2 are uppercase misnomers of the pharyngeal
#: gland cells g1/g2 (gland cells are conventionally lowercase); rename so they unify with the
#: g1/g2 gland cells shared by the Cook datasets.
_NEURON_GRAPH_ALIAS = {"G1": "g1", "G2": "g2"}


def classify_cell_type(nemanode_type: str | None) -> str:
    """Map the NemaNode ``typ`` code to our CellType enum.

    Mirrors neuron-graph's ``getTypeDisplayNames``: ``b`` is muscle; any code carrying a
    neuron letter (s/i/m/n) is a neuron; everything else (e.g. ``u`` marginal cells, empty)
    is non-neuronal / non-muscle → ``other``.
    """
    code = nemanode_type or ""
    if code == "b":
        return "muscle"
    if any(letter in code for letter in "simn"):
        return "neuron"
    return "other"


def _wbbt_ancestry(wbbt_path: Path) -> tuple[dict[str, str], dict[str, set[str]]]:
    """Return (curie → label, curie → is_a parents) from the OBO-graph JSON."""
    graph = json.loads(Path(wbbt_path).read_text())["graphs"][0]
    label: dict[str, str] = {}
    parents: dict[str, set[str]] = defaultdict(set)
    for node in graph["nodes"]:
        if "WBbt_" in node.get("id", ""):
            label["WBbt:" + node["id"].split("WBbt_")[1]] = node.get("lbl") or ""
    for edge in graph.get("edges", []):
        if (
            edge.get("pred") == "is_a"
            and "WBbt_" in edge.get("sub", "")
            and "WBbt_" in edge.get("obj", "")
        ):
            sub = "WBbt:" + edge["sub"].split("WBbt_")[1]
            obj = "WBbt:" + edge["obj"].split("WBbt_")[1]
            parents[sub].add(obj)
    return label, parents


def _cell_kind_from_wbbt(curie: str, label: dict[str, str], parents: dict[str, set[str]]) -> str:
    """Classify a cell as neuron / muscle / other from its WBBT term's ancestry labels."""
    seen: set[str] = set()
    stack = [curie]
    while stack:
        c = stack.pop()
        if c in seen:
            continue
        seen.add(c)
        stack.extend(parents.get(c, ()))
    text = " ".join(label.get(c, "") for c in seen).lower()
    if "neuron" in text:
        return "neuron"
    if "muscle" in text:
        return "muscle"
    return "other"


def _wbbt_class(
    name: str, curie: str, label: dict[str, str], parents: dict[str, set[str]]
) -> str | None:
    """Cell-class name for a Cook-only cell, from its WBBT term's ``is_a`` parents.

    A parent qualifies as the cell's class when its label is a strict name-prefix of the
    cell (e.g. R5AL/R5AR ``is_a`` "R5A"; CEM{D,V}{L,R} ``is_a`` "CEM") -- i.e. a bare
    cell-class token, not a generic type ("CA neuron", "pharyngeal muscle cell"). This
    reproduces the neuron-graph hermaphrodite classes exactly (validated) and, as neuron-graph
    does, leaves serially-repeated cells (CA1..CA9, CP1..CP6) and pharyngeal endpoints without
    a class. Returns the longest qualifying parent label, or None.
    """
    cands = [
        lab
        for p in parents.get(curie, ())
        if (lab := label.get(p)) and lab != name and name.startswith(lab)
    ]
    return max(cands, key=len) if cands else None


def _cell_id(name: str) -> str:
    return CELL_PREFIX + name


def _dataset_id(dataset_id: str) -> str:
    return DATASET_PREFIX + dataset_id


def _connection_id(dataset_id: str, pre: str, post: str, connection_type: str) -> str:
    return f"{CONN_PREFIX}{dataset_id}.{pre}.{post}.{_TYPE_CODE[connection_type]}"


@dataclass(frozen=True)
class BuildStats:
    """Summary of one build, for the CLI and tests."""

    cells: int
    datasets: int
    connections: int
    cells_with_anatomy: int
    connections_by_type: dict[str, int]
    unknown_connection_cells: int
    cells_by_sex: dict[str, int]
    datasets_by_sex: dict[str, int]
    genes: int = 0
    gene_expressions: int = 0
    neurotransmitter_assignments: int = 0
    predicted_synapse_signs: dict[str, int] = field(default_factory=dict)
    predicted_synapse_signs_male: dict[str, int] = field(default_factory=dict)
    predicted_synapse_signs_muscle: dict[str, int] = field(default_factory=dict)
    predicted_synapse_signs_muscle_male: dict[str, int] = field(default_factory=dict)


def _aggregate(records: list[ConnectionRecord], alias: dict[str, str]):
    """Sum weight by (dataset, pre, post, type); apply name aliases to endpoints.

    Mirrors neuron-graph's populate-connections (``synapseCount += ...``): duplicate listings
    of one edge in one dataset collapse into a single connection.
    """
    summed: dict[tuple[str, str, str, str], float] = {}
    for c in records:
        pre, post = alias.get(c.pre, c.pre), alias.get(c.post, c.post)
        key = (c.dataset_id, pre, post, c.connection_type)
        summed[key] = summed.get(key, 0.0) + c.weight
    return summed


#: Dataset id for the Cook 2020 SI6 gene-expression compilation.
_GENE_EXPRESSION_DATASET = "cook_2020_pharynx_expression"

#: Ripoll-Sanchez 2023 neuropeptidergic connectome: three range models, each its own dataset.
#: (filename, dataset id, range label) — descriptions built in the assemble step.
_NEUROPEPTIDE_MODELS = [
    ("short_range_network.csv", "ripoll_2023_neuropeptide_sr", "short-range"),
    ("mid_range_network.csv", "ripoll_2023_neuropeptide_mr", "mid-range"),
    ("long_range_network.csv", "ripoll_2023_neuropeptide_lr", "long-range"),
]

#: Bhattacharya 2019 innexin expression is split into a non-dauer and a dauer dataset so the
#: reported dauer plasticity is explicit ("both" -> both datasets; "only" -> one).
_INNEXIN_ND_DATASET = "bhattacharya_2019_innexin"
_INNEXIN_DA_DATASET = "bhattacharya_2019_innexin_dauer"
_NP_EXPRESSION_DATASET = "ripoll_2023_expression"
_MONOAMINE_DATASET = "ripoll_2023_monoamine"
_MONOAMINE_EXPRESSION_DATASET = "ripoll_2023_monoamine_expression"
_MONOAMINE_IONOTROPIC_DATASET = "cengen_2021_monoamine_ionotropic_expression"
#: Predicted chemical-synapse sign (Part C), derived in-build from presynaptic NT x postsynaptic
#: ionotropic receptor expression (Fenyves 2020 method). A provenance-only dataset: it mints no
#: connections, it records the derived `sign` on the hermaphrodite chemical connections.
_FENYVES_SIGN_DATASET = "fenyves_derived_synapse_sign"
#: The male counterpart (#110): same derivation, male connectome (cook_2019_male) x male
#: ionotropic-receptor expression (Morillo 2025 mmc12, prevalence-matched cutoff -- CeNGEN is
#: hermaphrodite-only). A separate provenance-only dataset so the two sexes' signs stay distinct.
_FENYVES_SIGN_DATASET_MALE = "fenyves_derived_synapse_sign_male"
#: The body-wall-muscle counterpart (Part D increment 1, #116): same derivation, hermaphrodite
#: connectome x curated BWM ionotropic-receptor expression (CeNGEN/Morillo are neurons-only, so NMJs
#: have no postsynaptic substrate and fall out as `unpredicted`). A separate provenance-only dataset
#: because the substrate source differs (curated literature, not CeNGEN); the neuron sign pass
#: excludes muscle posts so each NMJ gets exactly one substrate-appropriate prediction.
_FENYVES_SIGN_DATASET_MUSCLE = "fenyves_derived_synapse_sign_muscle"
#: The MALE body-wall-muscle counterpart (Part D increment 1 follow-on, #116): same derivation and
#: the SAME sex-neutral curated BWM substrate as the hermaphrodite muscle pass (BWM receptors are not
#: known to be dimorphic), applied to the male connectome's NMJs with male presynaptic NT. A separate
#: provenance-only dataset so the two sexes' NMJ signs stay distinct, mirroring the neuron layer.
_FENYVES_SIGN_DATASET_MUSCLE_MALE = "fenyves_derived_synapse_sign_muscle_male"
#: Morillo et al. 2025 male snRNA-seq atlas. Ligands (mmc8, per-neuron) and receptors (mmc12,
#: cluster-level) are separate layers, each one dataset per sex (resolutions kept distinct).
_MORILLO_HERM_DATASET = "morillo_2025_hermaphrodite"
_MORILLO_MALE_DATASET = "morillo_2025_male"
_MORILLO_HERM_RECEPTOR_DATASET = "morillo_2025_hermaphrodite_receptors"
_MORILLO_MALE_RECEPTOR_DATASET = "morillo_2025_male_receptors"
#: Male long-range neuropeptide connectome DERIVED in-build from the two Morillo male layers above
#: via the Ripoll/Beets pairs (the first male neuropeptidergic connectome; no vendored male matrix).
_MORILLO_MALE_NP_LR_DATASET = "morillo_2025_male_neuropeptide_lr"

#: Part D D2 — end-organ ⇄ neuron long-range neuropeptide connectome, DERIVED in-build by running the
#: SAME engine over CeNGEN neurons + the Ghaddar 2023 whole-body atlas end-organ tissue substrate
#: (data/ghaddar-2023-whole-body/). The binarised atlas substrate is its own expression dataset; the
#: two network datasets are a sensitivity pair at percent-cells cutoffs 2% (permissive) and 5%
#: (CeNGEN-calibrated). Hermaphrodite (young-adult atlas).
_ENDORGAN_EXPRESSION_DATASET = "ghaddar_2023_endorgan_expression"
_ENDORGAN_NP_LR_DATASETS = (
    (2.0, "circe_derived_neuropeptide_endorgan_lr_p2"),
    (5.0, "circe_derived_neuropeptide_endorgan_lr_p5"),
)

#: Part D D2c — monoamine end-organ targets, DERIVED in-build. The 19 aminergic neurons (monoamine
#: production is neuron-restricted) → end organs expressing a cognate monoamine GPCR, reusing the 14
#: Bentley pairs + the validated producer→monoamine attribution. Asymmetric (end-organ-as-target only).
#: Same 2%/5% atlas cutoffs and end-organ tissue nodes as the NP layer above.
_ENDORGAN_MONOAMINE_EXPRESSION_DATASET = "ghaddar_2023_endorgan_monoamine_expression"
_MONOAMINE_ENDORGAN_DATASETS = (
    (2.0, "circe_derived_monoamine_endorgan_p2"),
    (5.0, "circe_derived_monoamine_endorgan_p5"),
)

#: Part D D3 — curated non-GPCR growth-factor (IIS + TGF-beta) and mechanosensory edges, grounded in
#: primary literature (data/curated-growth-factor-tgfb/). Two datasets by modality / connection_type.
#: The end-organ cells these edges reach (hyp7 hypodermis, body-wall musculature) are minted here.
_CURATED_GF_DATASET = "curated_rtk_tgfb"
_CURATED_MECHANO_DATASET = "curated_mechanosensory"
#: End-organ tissue cells minted for D3 edges: cckg name -> (WBbt term).
_D3_TISSUE_CELLS = {
    "hyp7": "WBbt:0005734",  # hyp7 syncytium (hypodermis) — DBL-1/BMP body-size + immunity target
    "body_wall_muscle": "WBbt:0005813",  # body wall musculature — proprioceptive source (TRP-4/DVA)
}
_D3_CONNECTION_DATASET = {
    "neuroendocrine": _CURATED_GF_DATASET,
    "mechanosensory": _CURATED_MECHANO_DATASET,
}
#: Part D D4 — curated male copulatory-circuit monoamine edges (male-specific; monoamine production
#: is neuron/support-cell-restricted, so curated from the Garcia/Loer literature, not derived).
_CURATED_MALE_MONOAMINE_DATASET = "curated_male_monoamine"
#: Male end-organ cells minted for D4: cckg name -> WBbt term.
_D4_MALE_CELLS = {
    "diagonal_muscle": "WBbt:0005815",  # diagonal muscle (male tail) — serotonergic CP turning target
    "spicule_socket": "WBbt:0005309",  # spicule socket cell — dopaminergic sperm-release source
}

#: Contactomes (membrane adjacency), ingested as `adjacency` edges. Each is reconstructed from the
#: SAME EM volume as a synaptic connectome already in CIRCE, so synapses are a ~98-99% subset of
#: contacts (the within-animal validation of a contactome layer). All three are hermaphrodite.
_YIM_CONTACTOME_DATASET = "yim_2024_dauer_contactome"  # dauer; vs yim_2024_dauer synapses
_BRITTIN_L4_CONTACTOME_DATASET = "brittin_2021_l4_contactome"  # L4 (JSH); vs white_1986_jsh
_BRITTIN_ADULT_CONTACTOME_DATASET = (
    "brittin_2021_adult_contactome"  # adult (N2U); vs white_1986_n2u
)

#: Per-contactome dataset metadata (name, description) for the Dataset records.
_CONTACTOME_META: dict[str, tuple[str, str]] = {
    _YIM_CONTACTOME_DATASET: (
        "Yim et al. 2024 dauer contactome",
        "Observed physical membrane contacts (adjacencies) between neurons in the dauer, from Yim "
        "et al. 2024 (Nat Commun 15:1546, PMID 38413604) Supplementary Data 6. Undirected (stored "
        "both ways); weight = contact area (EM-measured). Reconstructed from the SAME volume as the "
        "dauer synaptic connectome (yim_2024_dauer), so it is the physical substrate that bounds "
        "those synapses (a synapse needs contact, so synapses are a subset of contacts). Not itself "
        "a synapse.",
    ),
    _BRITTIN_L4_CONTACTOME_DATASET: (
        "Brittin et al. 2021 L4 nerve-ring contactome",
        "Observed physical membrane contacts (adjacencies) between neurons in the L4 (JSH) nerve "
        "ring, from Brittin et al. 2021 (Nature 591:105, PMID 33627874) Supplementary Information 1. "
        "Undirected (stored both ways); weight = contact area in um^2 (EM-measured). Reconstructed "
        "from the SAME series White et al. 1986 scored L4 synapses in (white_1986_jsh), so synapses "
        "are a ~99% subset of these contacts. Not itself a synapse.",
    ),
    _BRITTIN_ADULT_CONTACTOME_DATASET: (
        "Brittin et al. 2021 adult nerve-ring contactome",
        "Observed physical membrane contacts (adjacencies) between neurons in the adult (N2U) nerve "
        "ring, from Brittin et al. 2021 (Nature 591:105, PMID 33627874) Supplementary Information 1. "
        "Undirected (stored both ways); weight = contact area in um^2 (EM-measured). Reconstructed "
        "from the SAME series White et al. 1986 scored adult synapses in (white_1986_n2u), so "
        "synapses are a ~98% subset of these contacts. Not itself a synapse.",
    ),
}

#: Sexually dimorphic male relabels: neurons CIRCE would fold under the hermaphrodite name but whose
#: male identity is a DISTINCT WBbt term ("called X in hermaphrodite"; audited against WBbt -- only
#: the PVP pair qualifies). Applied ONLY to male Cook data, so the male occurrence becomes the
#: male-specific cell and the hermaphrodite cell stays hermaphrodite-only. PVU/PVS are grounded via
#: cook_anatomy_curation.csv (WBbt:0007836 / WBbt:0007837).
_MALE_DIMORPHIC_ALIAS = {"PVPL": "PVU", "PVPR": "PVS"}

#: Bhattacharya class labels that don't map to a single CIRCE cell_class (IL1/IL2/RMD subclasses).
_INNEXIN_SPECIAL = {
    "IL1-L/R": ["IL1L", "IL1R"],
    "IL1-D/V": ["IL1DL", "IL1DR", "IL1VL", "IL1VR"],
    "IL2-L/R": ["IL2L", "IL2R"],
    "IL2-D/V": ["IL2DL", "IL2DR", "IL2VL", "IL2VR"],
    "RMDL/R": ["RMDL", "RMDR"],
    "RMDD/V": ["RMDDL", "RMDDR", "RMDVL", "RMDVR"],
}


def _resolve_innexin_neuron(label, by_class, names):
    """Bhattacharya neuron-class label -> the CIRCE member cells it covers."""
    if label in _INNEXIN_SPECIAL:
        return [c for c in _INNEXIN_SPECIAL[label] if c in names]
    if label in by_class:
        return sorted(by_class[label])
    if label + "n" in by_class:  # serial motor-neuron classes: DD -> DDn, VC -> VCn, ...
        return sorted(by_class[label + "n"])
    if label in names:  # single cell (AVG, ALA, I3, ...)
        return [label]
    return []


def _build_innexin_expression(dm, data, cells):
    """Genes + per-cell GeneExpression records for Bhattacharya innexin expression.

    Each class label expands to member cells; "both" yields a record in both the non-dauer and
    dauer datasets, "non-dauer_only"/"dauer_only" only in the respective one.
    """
    by_class: dict[str, list[str]] = defaultdict(list)
    names = set()
    for c in cells:
        names.add(c.name)
        if c.cell_class:
            by_class[str(c.cell_class)].append(c.name)
    genes = [
        dm.Gene(
            id=g.wbgene,
            symbol=g.symbol,
            category=g.category,
            systematic_name=g.systematic_name or None,
        )
        for g in sorted(data.genes, key=lambda g: g.symbol)
    ]
    ds_for = {
        "both": (_INNEXIN_ND_DATASET, _INNEXIN_DA_DATASET),
        "non-dauer_only": (_INNEXIN_ND_DATASET,),
        "dauer_only": (_INNEXIN_DA_DATASET,),
    }
    exprs, unmapped = [], set()
    for e in data.expressions:
        members = _resolve_innexin_neuron(e.neuron_label, by_class, names)
        if not members:
            unmapped.add(e.neuron_label)
            continue
        wbid = e.wbgene.split(":")[-1]
        suffix = f".{e.isoform}" if e.isoform else ""
        for name in members:
            for ds in ds_for[e.state]:
                exprs.append(
                    dm.GeneExpression(
                        id=f"cckg:expr/{ds}.{name}.{wbid}{suffix}",
                        cell=_cell_id(name),
                        gene=e.wbgene,
                        isoform=e.isoform or None,
                        dataset=_dataset_id(ds),
                        confidence="reported",
                    )
                )
    return genes, exprs, sorted(unmapped)


def _build_np_expression(dm, genes_map, records, cells, dataset=_NP_EXPRESSION_DATASET):
    """Genes + per-neuron GeneExpression for a Ripoll-Sanchez CeNGEN thr-4 expression substrate.

    Shared by the neuropeptide (NPP/GPCR) and monoamine (receptor) mechanistic layers. ``genes_map``
    is {symbol: gene} (each with ``.wbgene`` / ``.symbol`` / ``.category`` and optional
    ``.systematic_name``); ``records`` is a list of (cell, gene_symbol); ``dataset`` is the owning
    gene-expression dataset id. Returns (genes, expressions, unmapped_cells). Genes are keyed by
    WBGene so any that already exist in the graph (Cook/innexin) are shared, not duplicated — the
    caller dedupes by id.
    """
    genes = [
        dm.Gene(
            id=g.wbgene,
            symbol=g.symbol,
            category=g.category,
            systematic_name=getattr(g, "systematic_name", None) or None,
        )
        for g in sorted(genes_map.values(), key=lambda g: g.symbol)
    ]
    names = {c.name for c in cells}
    exprs, unmapped = [], set()
    for cell, symbol in records:
        if cell not in names:
            unmapped.add(cell)
            continue
        g = genes_map[symbol]
        wbid = g.wbgene.split(":")[-1]
        exprs.append(
            dm.GeneExpression(
                id=f"cckg:expr/{dataset}.{cell}.{wbid}",
                cell=_cell_id(cell),
                gene=g.wbgene,
                dataset=_dataset_id(dataset),
                confidence="reported",
            )
        )
    return genes, exprs, sorted(unmapped)


def _build_morillo_expression(dm, genes_map, records, cells, sex, dataset, groupings=None):
    """Genes + per-cell GeneExpression for one Morillo 2025 sex sheet (class/grouping labels expanded).

    Like ``_build_np_expression``, but Morillo columns are at cell, class, or *serial-homolog
    grouping* level. A label resolves in this order:

    * an **individual cell** present in ``sex`` -> one ``reported`` call;
    * a **neuron class** -> its member cells present in ``sex``, ``reported`` (as with CeNGEN);
    * a **grouping** (``groupings``: label -> member cells, from morillo_groupings.csv) -> its
      members present in ``sex``, tagged ``grouped`` -- a class-aggregate, not a per-cell call.

    When a cell gets both a per-cell/class (``reported``) and a grouping (``grouped``) call for the
    same gene, ``reported`` wins (a grouping never downgrades a real per-cell measurement). Returns
    (genes, expressions, unmapped_labels); genes are keyed by WBGene so they share with gene nodes
    already in the graph.
    """
    groupings = groupings or {}
    genes = [
        dm.Gene(
            id=g.wbgene,
            symbol=g.symbol,
            category=g.category,
            systematic_name=getattr(g, "systematic_name", None) or None,
        )
        for g in sorted(genes_map.values(), key=lambda g: g.symbol)
    ]
    names = {c.name for c in cells if sex in {str(s) for s in c.sexes}}
    members: dict[str, list[str]] = defaultdict(list)
    for c in cells:
        if c.cell_class and sex in {str(s) for s in c.sexes}:
            members[str(c.cell_class)].append(c.name)
    # valid cell/class labels in ANY sex -- a label valid only in the other sex is a cross-sex
    # column (mmc12 lists all clusters in every sheet) and is skipped, not an error.
    valid_any = {c.name for c in cells} | {str(c.cell_class) for c in cells if c.cell_class}
    # (cell_name, wbgene) -> confidence; reported overrides grouped.
    best: dict[tuple[str, str], str] = {}
    unmapped = set()
    for label, symbol in records:
        if label in names:
            targets, conf = [label], "reported"
        elif label in members:
            targets, conf = sorted(members[label]), "reported"
        elif label in groupings:
            targets = sorted(m for m in groupings[label] if m in names)  # sex-present members only
            conf = "grouped"
        else:
            if label not in valid_any:
                unmapped.add(label)
            continue
        if not targets:
            continue  # e.g. a male-only grouping (RnA) appearing in the hermaphrodite sheet
        wbgene = genes_map[symbol].wbgene
        for name in targets:
            key = (name, wbgene)
            if best.get(key) == "reported":
                continue  # never downgrade a per-cell/class call to grouped
            best[key] = conf
    exprs = [
        dm.GeneExpression(
            id=f"cckg:expr/{dataset}.{name}.{wbgene.split(':')[-1]}",
            cell=_cell_id(name),
            gene=wbgene,
            dataset=_dataset_id(dataset),
            confidence=conf,
        )
        for (name, wbgene), conf in sorted(best.items())
    ]
    return genes, exprs, sorted(unmapped)


def _si6_class(label: str, valid_classes: set[str]) -> str | None:
    """Map an SI6 class label ("I1L/R", "M3L/R", "MCL", "I3") to a CIRCE cell_class."""
    for cand in (label, label.replace("L/R", ""), label[:-1] if label[-1:] in "LR" else label):
        if cand in valid_classes:
            return cand
    return None


def _build_gene_expression(dm, ge_data, cells):
    """Genes + per-cell GeneExpression records (SI6 class rows expanded to member cells)."""
    by_class: dict[str, list[str]] = defaultdict(list)
    for c in cells:
        if c.cell_class:
            by_class[str(c.cell_class)].append(c.name)
    valid = set(by_class)
    genes = [
        dm.Gene(
            id=g.wbgene, symbol=g.symbol, category=g.category, systematic_name=g.systematic_name
        )
        for g in sorted(ge_data.genes, key=lambda g: g.symbol)
    ]
    exprs, unmapped = [], set()
    for e in ge_data.expressions:
        cls = _si6_class(e.class_label, valid)
        if cls is None:
            unmapped.add(e.class_label)
            continue
        wbid = e.wbgene.split(":")[-1]
        suffix = f".{e.isoform}" if e.isoform else ""
        for name in sorted(by_class[cls]):
            exprs.append(
                dm.GeneExpression(
                    id=f"cckg:expr/{_GENE_EXPRESSION_DATASET}.{name}.{wbid}{suffix}",
                    cell=_cell_id(name),
                    gene=e.wbgene,
                    isoform=e.isoform or None,
                    dataset=_dataset_id(_GENE_EXPRESSION_DATASET),
                    confidence=e.confidence,
                )
            )
    return genes, exprs, sorted(unmapped)


def assemble(
    data_dir: Path,
    wbbt_path: Path,
    curation_path: Path | None = None,
    endpoint_cells_path: Path | None = None,
    nt_curation_path: Path | None = None,
    cook_xlsx_path: Path | None = None,
    cook_aliases_path: Path | None = None,
    cook_anatomy_path: Path | None = None,
    cook_2020_edges_path: Path | None = None,
    bhatla_i2_path: Path | None = None,
    dauer_path: Path | None = None,
    gene_expr_xlsx_path: Path | None = None,
    gene_map_path: Path | None = None,
    life_stage_path: Path | None = None,
    neurotransmitter_path: Path | None = None,
    atlas_only_cells_path: Path | None = None,
    innexin_expr_path: Path | None = None,
    innexin_gene_map_path: Path | None = None,
    neuropeptide_dir: Path | None = None,
    neuropeptide_pairs_path: Path | None = None,
    neuropeptide_genes_path: Path | None = None,
    neuropeptide_expression_path: Path | None = None,
    monoamine_network_path: Path | None = None,
    monoamine_pairs_path: Path | None = None,
    monoamine_genes_path: Path | None = None,
    monoamine_expression_path: Path | None = None,
    monoamine_edge_pairs_path: Path | None = None,
    monoamine_ionotropic_genes_path: Path | None = None,
    monoamine_ionotropic_expression_path: Path | None = None,
    ionotropic_receptor_genes_path: Path | None = None,
    ionotropic_receptor_expression_path: Path | None = None,
    morillo_male_ionotropic_expression_path: Path | None = None,
    muscle_ionotropic_expression_path: Path | None = None,
    morillo_genes_path: Path | None = None,
    morillo_herm_expression_path: Path | None = None,
    morillo_male_expression_path: Path | None = None,
    morillo_receptor_genes_path: Path | None = None,
    morillo_herm_receptor_expression_path: Path | None = None,
    morillo_male_receptor_expression_path: Path | None = None,
    morillo_groupings_path: Path | None = None,
    yim_contactome_path: Path | None = None,
    brittin_l4_contactome_path: Path | None = None,
    brittin_adult_contactome_path: Path | None = None,
    ghaddar_atlas_path: Path | None = None,
    growth_factor_genes_path: Path | None = None,
    growth_factor_pairs_path: Path | None = None,
    growth_factor_edges_path: Path | None = None,
    curated_male_monoamine_edges_path: Path | None = None,
) -> tuple[object, BuildStats]:
    """Assemble a Connectome data-model object plus build stats.

    Curation/endpoint/nt args behave as before. When ``cook_xlsx_path`` is given (with its
    ``cook_aliases_path`` and ``cook_anatomy_path``), the Cook et al. 2019 male + hermaphrodite
    connectomes are merged in as sex-tagged datasets, producing a unified sex-aware graph. When
    ``cook_2020_edges_path`` is given, the Cook et al. 2020 pharyngeal connectome is merged in as
    an additional (hermaphrodite) dataset over the same cells.
    """
    dm: ModuleType = datamodel()
    data = load_neuron_graph(data_dir)
    # Drop byte-identical duplicate datasets (see _REDUNDANT_NG_DATASETS) before assembly.
    data = replace(
        data,
        datasets=[d for d in data.datasets if d.id not in _REDUNDANT_NG_DATASETS],
        connections=[c for c in data.connections if c.dataset_id not in _REDUNDANT_NG_DATASETS],
    )
    index = WBBTIndex.from_obograph(wbbt_path)
    curation = load_curation(curation_path) if curation_path else None
    endpoint_cells = load_endpoint_cells(endpoint_cells_path) if endpoint_cells_path else []
    atlas_only_cells = load_atlas_only_cells(atlas_only_cells_path) if atlas_only_cells_path else []
    nt_curation = load_nt_curation(nt_curation_path) if nt_curation_path else {}

    cell_records: dict[str, CellRecord] = {c.name: c for c in data.cells}
    stub_names = {ec.name for ec in endpoint_cells}
    anatomy_by_name = {
        m.cell_name: m.wbbt_id for m in match_cells(data.cells, index, curation) if m.wbbt_id
    }

    # sex-presence per cell name (derived from which sexes each cell is present in)
    sexes: dict[str, set[str]] = defaultdict(set)
    for c in data.cells:
        sexes[c.name].add(_HERMAPHRODITE)  # neuron-graph is hermaphrodite
    # Endpoint cells are class-level placeholders (see below): they carry no sex-presence,
    # so they are deliberately NOT seeded here.

    # --- Cook (optional): reconcile names, mint new cells, tag datasets by sex ---
    # Two bundles, folded identically: 2019 whole-animal (male + hermaphrodite) and 2020 pharynx.
    cook = read_cook(cook_xlsx_path) if cook_xlsx_path else None
    cook_2020 = read_cook_2020(cook_2020_edges_path) if cook_2020_edges_path else None
    cook_bundles = [b for b in (cook, cook_2020) if b]
    bhatla = read_bhatla_i2(bhatla_i2_path) if bhatla_i2_path else None
    dauer = read_dauer(dauer_path) if dauer_path else None
    neuropeptide_nets = []
    if neuropeptide_dir:
        for fname, did, label in _NEUROPEPTIDE_MODELS:
            neuropeptide_nets.append(
                read_neuropeptide_network(
                    Path(neuropeptide_dir) / fname,
                    did,
                    f"Ripoll-Sanchez et al. 2023 neuropeptide connectome ({label})",
                    (
                        "Predicted extrasynaptic neuropeptide signaling network "
                        f"({label} diffusion model) from Ripoll-Sanchez et al. 2023 (Neuron "
                        "111:3570). Directed; weight = number of NPP-GPCR pathways. CeNGEN "
                        "threshold-4 expression + EC50 <= 500 nM. Predicted, not observed synapses."
                    ),
                )
            )
    monoamine_conns = (
        read_monoamine_network(monoamine_network_path, _MONOAMINE_DATASET)
        if monoamine_network_path
        else []
    )
    # Contactomes (membrane adjacency): dataset id -> undirected (a, b, contact_area) edge list.
    contactomes: dict[str, list] = {}
    _contactome_paths = [
        (_YIM_CONTACTOME_DATASET, yim_contactome_path),
        (_BRITTIN_L4_CONTACTOME_DATASET, brittin_l4_contactome_path),
        (_BRITTIN_ADULT_CONTACTOME_DATASET, brittin_adult_contactome_path),
    ]
    if any(p for _, p in _contactome_paths):
        from celegans_connectome_kg.ingest.contactome import read_contactome

        for did, path in _contactome_paths:
            if path:
                contactomes[did] = read_contactome(path)
    cook_alias = load_cook_aliases(cook_aliases_path) if cook_aliases_path else {}
    cook_anatomy = load_curation(cook_anatomy_path) if cook_anatomy_path else {}
    dataset_life_stage = load_dataset_life_stage(life_stage_path) if life_stage_path else {}
    dataset_sex: dict[str, str] = {d.id: _HERMAPHRODITE for d in data.datasets}
    cook_new_cells: dict[str, str] = {}  # canonical name -> wbbt id (cells not in neuron-graph)
    if bhatla:
        dataset_sex[bhatla.dataset_id] = bhatla.sex
    if dauer:
        dataset_sex[dauer.dataset_id] = dauer.sex
    for net in neuropeptide_nets:
        dataset_sex[net.dataset_id] = net.sex
    if monoamine_conns:
        dataset_sex[_MONOAMINE_DATASET] = _HERMAPHRODITE
    for did in contactomes:
        dataset_sex[did] = _HERMAPHRODITE
    for bundle in cook_bundles:
        for d in bundle.datasets:
            dataset_sex[d.id] = d.sex
        for sex, names in bundle.cells_by_sex.items():
            for n in names:
                canonical = cook_alias.get(n, n)
                if sex == _MALE:  # dimorphic relabel: male PVPL/PVPR are really PVU/PVS
                    canonical = _MALE_DIMORPHIC_ALIAS.get(canonical, canonical)
                sexes[canonical].add(sex)
                if canonical not in cell_records and canonical not in stub_names:
                    cook_new_cells[canonical] = cook_anatomy.get(canonical, "")

    kind_label, kind_parents = _wbbt_ancestry(wbbt_path)

    def sexes_of(name: str) -> list[str]:
        return sorted(sexes.get(name, set()))

    # --- Cells: neuron-graph cells, endpoint stubs, then Cook-only cells ---
    cells = [
        dm.Cell(
            id=_cell_id(c.name),
            name=c.name,
            cell_type=classify_cell_type(c.nemanode_type),
            anatomy=anatomy_by_name.get(c.name),
            cell_class=c.cell_class,
            neurotransmitter=nt_curation.get(c.name, c.neurotransmitter),
            nemanode_type=c.nemanode_type,
            embryonic=c.embryonic,
            in_head=c.in_head,
            in_tail=c.in_tail,
            sexes=sexes_of(c.name),
        )
        for c in sorted(data.cells, key=lambda c: c.name)
    ]
    cells += [
        dm.Cell(
            id=_cell_id(ec.name),
            name=ec.name,
            cell_type=ec.cell_type,
            anatomy=ec.wbbt_id,
            # Endpoint stubs carry no sex-presence (empty sexes): they are only observed as
            # connection endpoints, so inferring sex from dataset membership would be spurious.
            # Most are class-/group-level placeholders (unspecified=True); a few are specific
            # cells merely absent from neuron-graph's neuron list (e.g. exc_duct).
            sexes=[],
            unspecified=ec.unspecified,
        )
        for ec in sorted(endpoint_cells, key=lambda ec: ec.name)
    ]
    cells += [
        dm.Cell(
            id=_cell_id(name),
            name=name,
            cell_type=_cell_kind_from_wbbt(wbbt, kind_label, kind_parents) if wbbt else "other",
            anatomy=wbbt or None,
            cell_class=_wbbt_class(name, wbbt, kind_label, kind_parents) if wbbt else None,
            sexes=sexes_of(name),
        )
        for name, wbbt in sorted(cook_new_cells.items())
    ]
    # Atlas-only cells: neurons present in a reference atlas (Wang 2024) but in no connectome
    # dataset. Minted (grounded, sexed) so their atlas annotations attach; they carry no edges.
    cells += [
        dm.Cell(
            id=_cell_id(ac.name),
            name=ac.name,
            cell_type=ac.cell_type,
            anatomy=ac.wbbt_id,
            sexes=[ac.sex] if ac.sex else [],
        )
        for ac in sorted(atlas_only_cells, key=lambda ac: ac.name)
    ]

    # --- Datasets (with sex + curated life stage) ---
    dataset_defs = [(d.id, d.name, d.description) for d in data.datasets]
    for bundle in cook_bundles:
        dataset_defs += [(d.id, d.name, d.description) for d in bundle.datasets]
    if bhatla:
        dataset_defs.append((bhatla.dataset_id, bhatla.dataset_name, bhatla.dataset_description))
    if dauer:
        dataset_defs.append((dauer.dataset_id, dauer.dataset_name, dauer.dataset_description))
    for net in neuropeptide_nets:
        dataset_defs.append((net.dataset_id, net.dataset_name, net.dataset_description))
    if monoamine_conns:
        dataset_defs.append(
            (
                _MONOAMINE_DATASET,
                "Ripoll-Sanchez et al. 2023 monoamine connectome",
                (
                    "Predicted extrasynaptic monoamine signaling network from Ripoll-Sanchez et al. "
                    "2023 (Neuron 111:3570), receptor pairs from Bentley et al. 2016. A source "
                    "produces a monoamine (serotonin/dopamine/octopamine/tyramine) and the target "
                    "expresses a cognate GPCR; directed, weight = number of monoamine-receptor "
                    "pathways. Predicted, not observed synapses."
                ),
            )
        )
    for did in contactomes:
        name, desc = _CONTACTOME_META[did]
        dataset_defs.append((did, name, desc))
    datasets = [
        dm.Dataset(
            id=_dataset_id(did),
            name=name,
            description=desc,
            sex=dataset_sex[did],
            life_stage=dataset_life_stage.get(did),
        )
        for did, name, desc in sorted(dataset_defs)
    ]

    # --- Connections: neuron-graph (G1/G2 gland-misnomer rename) + Cook bundles (aliased) ---
    summed = _aggregate(data.connections, _NEURON_GRAPH_ALIAS)

    def _male_dimorphic(c):
        """Relabel a male-dataset connection's dimorphic endpoints (PVPL/PVPR -> PVU/PVS)."""
        if dataset_sex.get(c.dataset_id) != _MALE:
            return c
        pre = _MALE_DIMORPHIC_ALIAS.get(c.pre, c.pre)
        post = _MALE_DIMORPHIC_ALIAS.get(c.post, c.post)
        return c if (pre, post) == (c.pre, c.post) else replace(c, pre=pre, post=post)

    for bundle in cook_bundles:
        conns = [_male_dimorphic(c) for c in bundle.connections]
        for key, w in _aggregate(conns, cook_alias).items():
            summed[key] = summed.get(key, 0.0) + w
    if bhatla:
        for key, w in _aggregate(bhatla.connections, {}).items():
            summed[key] = summed.get(key, 0.0) + w
    if dauer:
        for key, w in _aggregate(dauer.connections, {}).items():
            summed[key] = summed.get(key, 0.0) + w
    for net in neuropeptide_nets:
        for key, w in _aggregate(net.connections, {}).items():
            summed[key] = summed.get(key, 0.0) + w
    if monoamine_conns:
        for key, w in _aggregate(monoamine_conns, {}).items():
            summed[key] = summed.get(key, 0.0) + w
    # Contactomes (Yim 2024 dauer; Brittin 2021 L4 + adult): undirected membrane contacts -> an
    # `adjacency` edge in BOTH orientations (physical apposition has no pre/post), same convention
    # as gap junctions.
    for did, edges in contactomes.items():
        for a, b, w in edges:
            for x, y in ((a, b), (b, a)):
                key = (did, x, y, "adjacency")
                summed[key] = summed.get(key, 0.0) + w

    connections = []
    for (did, pre, post, ctype), weight in sorted(summed.items()):
        # Functional (Randi 2023) weights are signed (+ excitatory, - inhibitory). Split that into a
        # non-negative magnitude (weight) + an explicit sign, so weight is >= 0 for every type.
        sign = None
        if ctype == "functional" and weight != 0:
            sign = "excitatory" if weight > 0 else "inhibitory"
            weight = abs(weight)
        connections.append(
            dm.Connection(
                id=_connection_id(did, pre, post, ctype),
                pre=_cell_id(pre),
                post=_cell_id(post),
                connection_type=ctype,
                weight=weight,
                sign=sign,
                dataset=_dataset_id(did),
                evidence=[
                    dm.Evidence(
                        evidence_type="aggregated_weight",
                        dataset=_dataset_id(did),
                        value=str(weight),
                    )
                ],
            )
        )

    referenced = {pre for _, pre, _, _ in summed} | {post for _, _, post, _ in summed}
    known = set(cell_records) | stub_names | set(cook_new_cells)
    unknown_cells = sorted(name for name in referenced if name not in known)

    # --- Gene expression (optional): Cook 2020 SI6 per-cell expression ---
    genes, gene_expressions = [], []
    if gene_expr_xlsx_path and gene_map_path:
        from celegans_connectome_kg.ingest.gene_expression import read_gene_expression

        ge_data = read_gene_expression(gene_expr_xlsx_path, gene_map_path)
        datasets.append(
            dm.Dataset(
                id=_dataset_id(_GENE_EXPRESSION_DATASET),
                name="Cook et al. 2020 pharyngeal gene expression",
                description=(
                    "Per-cell expression of neurotransmitter-receptor, innexin and neuropeptide "
                    "genes in pharyngeal neurons, compiled from the literature by Cook et al. 2020 "
                    "(Supplemental Data 6). Genes keyed to WormBase gene ids via the Alliance."
                ),
                sex=_HERMAPHRODITE,
                life_stage=dataset_life_stage.get(_GENE_EXPRESSION_DATASET),
            )
        )
        genes, gene_expressions, unmapped = _build_gene_expression(dm, ge_data, cells)
        if unmapped:
            raise ValueError(f"SI6 class labels not mapped to a cell_class: {unmapped}")

    # --- Innexin expression (optional): Bhattacharya 2019 Fig 1B, non-dauer + dauer datasets ---
    if innexin_expr_path and innexin_gene_map_path:
        from celegans_connectome_kg.ingest.innexin_expression import read_innexin_expression

        inx_data = read_innexin_expression(innexin_expr_path, innexin_gene_map_path)
        datasets += [
            dm.Dataset(
                id=_dataset_id(_INNEXIN_ND_DATASET),
                name="Bhattacharya et al. 2019 innexin expression (non-dauer)",
                description=(
                    "Neuronal expression of gap-junction innexin genes in non-dauer animals, from "
                    "Bhattacharya et al. 2019 (Cell 176:1174-1189, Fig 1B). Reporter-based; genes "
                    "keyed to WormBase gene ids."
                ),
                sex=_HERMAPHRODITE,
            ),
            dm.Dataset(
                id=_dataset_id(_INNEXIN_DA_DATASET),
                name="Bhattacharya et al. 2019 innexin expression (dauer)",
                description=(
                    "Neuronal innexin gene expression in the dauer stage, from Bhattacharya et al. "
                    "2019 (Fig 1B); the dauer counterpart of the non-dauer dataset."
                ),
                sex=_HERMAPHRODITE,
                life_stage="dauer",
            ),
        ]
        inx_genes, inx_exprs, inx_unmapped = _build_innexin_expression(dm, inx_data, cells)
        if inx_unmapped:
            raise ValueError(f"innexin neuron labels not mapped to cells: {inx_unmapped}")
        seen_gene_ids = {g.id for g in genes}
        genes += [g for g in inx_genes if g.id not in seen_gene_ids]  # dedup vs Cook innexins
        gene_expressions += inx_exprs

    # --- Neurotransmitter assignments (optional): Wang 2024 per-sex atlas (eLife 95402) ---
    # Reified, sex-qualified NT calls for male-specific and sexually-dimorphic neurons. The
    # unqualified Cell.neurotransmitter (hermaphrodite / neuron-graph) is left untouched.
    neurotransmitter_assignments = []
    if neurotransmitter_path:
        from celegans_connectome_kg.ingest.neurotransmitter import (
            SOURCE as NT_SOURCE,
            read_neurotransmitters,
        )

        cell_names = {c.name for c in cells}
        for rec in read_neurotransmitters(neurotransmitter_path):
            if rec.cell not in cell_names:
                continue  # atlas cell absent from the connectome (e.g. CP0, DX4, EF4)
            neurotransmitter_assignments.append(
                dm.NeurotransmitterAssignment(
                    id=f"cckg:nt/{rec.cell}.{rec.sex}",
                    cell=_cell_id(rec.cell),
                    sex=rec.sex,
                    neurotransmitter=rec.neurotransmitter,
                    confidence=rec.confidence,
                    source=NT_SOURCE,
                    description=rec.note,
                )
            )

    # --- Predicted chemical-synapse sign (Part C): Fenyves 2020 derivation (optional) ---------
    # Derive an excitatory/inhibitory sign for every hermaphrodite chemical synapse from the
    # presynaptic transmitter x postsynaptic ionotropic receptor expression, and record it on the
    # existing chemical `Connection`s (no new connections). Provenance is a `predicted_sign`
    # Evidence entry tagging the derived dataset; "complex"/"unpredicted" leave `sign` unset but
    # keep the Evidence so which-of-the-two is queryable. See docs/proposals and the data MANIFEST.
    predicted_sign_outcomes: dict[str, int] = {}
    predicted_sign_outcomes_male: dict[str, int] = {}
    predicted_sign_outcomes_muscle: dict[str, int] = {}
    predicted_sign_outcomes_muscle_male: dict[str, int] = {}
    if ionotropic_receptor_genes_path and ionotropic_receptor_expression_path:
        from celegans_connectome_kg.ingest.synapse_sign import (
            SOURCE as SIGN_SOURCE,
            classify_sign,
            decode_fast_transmitters,
            read_receptor_catalog,
            read_receptor_expression,
        )
        from celegans_connectome_kg.ingest.yim_2024_dauer import DATASET_ID as _DAUER_DATASET

        catalog = read_receptor_catalog(ionotropic_receptor_genes_path)
        # Base presynaptic NT identity: the neuron-graph assignment (Cell.neurotransmitter, already
        # nt-curated). Per sex it is refined by Wang 2024's dimorphic calls for that sex below.
        base_nt: dict[str, str] = {c.name: str(c.neurotransmitter or "") for c in cells}
        cell_kind: dict[str, str] = {c.name: str(c.cell_type) for c in cells}
        wang_nt = []
        if neurotransmitter_path:
            from celegans_connectome_kg.ingest.neurotransmitter import read_neurotransmitters

            wang_nt = list(read_neurotransmitters(neurotransmitter_path))

        def _derive_signs(
            sex: str,
            expression_path: Path,
            dataset_id: str,
            dataset_name: str,
            dataset_description: str,
            post_kinds: frozenset[str] = frozenset({"neuron", "muscle", "other"}),
        ) -> dict[str, int]:
            """Derive + record the predicted sign for one sex's chemical synapses. Sign is a
            property of the (pre, post) biology, so it is computed once per ordered pair and
            applied to every eligible connection. ``post_kinds`` limits the pass to connections
            whose postsynaptic ``cell_type`` is in the set, so the CeNGEN-derived neuron pass and
            the curated-muscle pass partition the NMJs by substrate (each connection gets exactly
            one predicted-sign dataset). Returns the outcome tally."""
            expressed_by_cell = read_receptor_expression(expression_path)
            nt_by_cell = dict(base_nt)
            for rec in wang_nt:
                if rec.sex == sex:
                    nt_by_cell[rec.cell] = rec.neurotransmitter
            outcomes: dict[str, int] = {}
            sign_cache: dict[tuple[str, str], tuple[str | None, str]] = {}
            for conn in connections:
                if str(conn.connection_type) != "chemical":
                    continue
                did = str(conn.dataset).removeprefix(DATASET_PREFIX)
                # This sex only; dauer excluded (stage-specific remodeling + expression make adult
                # CeNGEN least applicable there -- other stages share the standard adult caveat).
                if dataset_sex.get(did) != sex or did == _DAUER_DATASET:
                    continue
                pre = str(conn.pre).removeprefix(CELL_PREFIX)
                post = str(conn.post).removeprefix(CELL_PREFIX)
                if cell_kind.get(post, "other") not in post_kinds:
                    continue
                if (pre, post) not in sign_cache:
                    sign_cache[(pre, post)] = classify_sign(
                        decode_fast_transmitters(nt_by_cell.get(pre)),
                        expressed_by_cell.get(post, set()),
                        catalog,
                    )
                sign, outcome = sign_cache[(pre, post)]
                if outcome == "out_of_scope":  # pre has no fast transmitter -> not ionotropic
                    continue
                outcomes[outcome] = outcomes.get(outcome, 0) + 1
                if sign is not None:
                    conn.sign = sign
                conn.evidence.append(
                    dm.Evidence(
                        evidence_type="predicted_sign",
                        dataset=_dataset_id(dataset_id),
                        value=outcome,
                        source=SIGN_SOURCE,
                    )
                )
            datasets.append(
                dm.Dataset(
                    id=_dataset_id(dataset_id),
                    name=dataset_name,
                    description=dataset_description,
                    sex=sex,
                )
            )
            return outcomes

        predicted_sign_outcomes = _derive_signs(
            _HERMAPHRODITE,
            ionotropic_receptor_expression_path,
            _FENYVES_SIGN_DATASET,
            "Predicted chemical-synapse sign (Fenyves 2020 derivation)",
            (
                "Predicted excitatory/inhibitory polarity of the hermaphrodite chemical synapses "
                "(dauer excluded), derived in-build by the Fenyves et al. 2020 method (PLoS "
                "Comput Biol 16:e1007974): for pre->post, the presynaptic fast transmitter "
                "(acetylcholine/glutamate/GABA; neuron-graph + Wang 2024 hermaphrodite NT) is "
                "matched to the ionotropic receptor genes post expresses (CeNGEN threshold 4) -- "
                "cation-only receptors -> excitatory, anion-only -> inhibitory, mixed -> complex "
                "(sign unset), none -> unpredicted (sign unset). Receptor cation/anion calls "
                "reproduce the paper's S1 Table. Covers synapses onto neurons and other "
                "non-muscle cells (CeNGEN's substrate); NMJs onto muscle are signed from the "
                "curated body-wall-muscle substrate instead (fenyves_derived_synapse_sign_muscle). "
                "Provenance only: this dataset mints no "
                "connections; it records `sign` + a `predicted_sign` evidence note on the "
                "chemical connections. Predictions, not measurements; adult expression applied "
                "across stages; cation=excitatory/anion=inhibitory is the method's assumption."
            ),
            frozenset({"neuron", "other"}),
        )
        # Male counterpart (#110): same engine, male connectome x male receptor expression. CeNGEN
        # is hermaphrodite-only, so the postsynaptic substrate is Morillo 2025 male snRNA (mmc12,
        # prevalence-matched cutoff); presynaptic NT is refined by Wang 2024's MALE dimorphic calls.
        if morillo_male_ionotropic_expression_path:
            predicted_sign_outcomes_male = _derive_signs(
                _MALE,
                morillo_male_ionotropic_expression_path,
                _FENYVES_SIGN_DATASET_MALE,
                "Predicted chemical-synapse sign, male (Fenyves 2020 derivation)",
                (
                    "Predicted excitatory/inhibitory polarity of the MALE chemical synapses "
                    "(Cook et al. 2019 male connectome), derived in-build by the Fenyves et al. "
                    "2020 method (PLoS Comput Biol 16:e1007974): for pre->post, the presynaptic "
                    "fast transmitter (acetylcholine/glutamate/GABA; neuron-graph + Wang 2024 MALE "
                    "dimorphic NT) is matched to the ionotropic receptor genes post expresses -- "
                    "cation-only -> excitatory, anion-only -> inhibitory, mixed -> complex (sign "
                    "unset), none -> unpredicted (sign unset). The postsynaptic substrate is the "
                    "Morillo et al. 2025 male single-nucleus atlas (mmc12), binarized at a "
                    "prevalence-matched cutoff calibrated to CeNGEN threshold-4 (CeNGEN is "
                    "hermaphrodite-only). No male signed connectome exists to validate against, so "
                    "this is a genuine prediction; the same caveats as the hermaphrodite layer "
                    "apply, plus snRNA (nucleus) vs CeNGEN scRNA and the glutamatergic over-call. "
                    "Covers synapses onto neurons and other non-muscle cells; male NMJs onto "
                    "body-wall muscle are signed from the curated BWM substrate instead "
                    "(fenyves_derived_synapse_sign_muscle_male). "
                    "Provenance only: mints no connections; records `sign` + a `predicted_sign` "
                    "evidence note on the male chemical connections."
                ),
                frozenset({"neuron", "other"}),
            )
        # Muscle NMJ counterpart (Part D, #116): same engine, hermaphrodite NMJs x curated muscle
        # ionotropic-receptor expression. CeNGEN/Morillo are neurons-only, so the postsynaptic
        # substrate for NMJs is a curated muscle receptor set covering body-wall, pharyngeal (pm4/pm5)
        # and enteric muscle. The hermaphrodite neuron pass above excludes muscle posts, so this pass
        # owns them -- each NMJ gets exactly one predicted-sign dataset.
        if muscle_ionotropic_expression_path:
            predicted_sign_outcomes_muscle = _derive_signs(
                _HERMAPHRODITE,
                muscle_ionotropic_expression_path,
                _FENYVES_SIGN_DATASET_MUSCLE,
                "Predicted neuromuscular-junction sign, muscle (Fenyves 2020 derivation)",
                (
                    "Predicted excitatory/inhibitory polarity of the hermaphrodite NEUROMUSCULAR "
                    "JUNCTIONS onto muscle, derived in-build by the Fenyves et al. 2020 method (PLoS "
                    "Comput Biol 16:e1007974): for pre->post, the presynaptic fast transmitter "
                    "(acetylcholine/glutamate/GABA; neuron-graph + Wang 2024 NT) is matched to the "
                    "ionotropic receptor genes the muscle expresses -- cation-only -> excitatory, "
                    "anion-only -> inhibitory, mixed -> complex (sign unset), none -> unpredicted "
                    "(sign unset). CeNGEN/Morillo profile neurons only, so the postsynaptic substrate "
                    "is a CURATED muscle receptor set from primary literature (see "
                    "data/muscle-ionotropic-receptors), the non-neuronal receptor complements with a "
                    "textbook ground truth: body-wall muscle (L-AChR/N-AChR acetylcholine cation + "
                    "GABA-A unc-49 anion -> cholinergic excitatory, GABAergic inhibitory, "
                    "glutamatergic unpredicted); pharyngeal pm4/pm5 (eat-2 nicotinic cation + "
                    "avr-15/glc-2 GluCl anion -> cholinergic excitatory, M3 glutamatergic "
                    "inhibitory); enteric/defecation muscle (exp-1/lgc-35 GABA-gated CATION -> GABA "
                    "excitatory, the textbook exception). Vulval and male-specific sex muscles have "
                    "no curated complement, so their NMJs stay unpredicted (follow-ons). Provenance "
                    "only: mints no connections; records `sign` + a `predicted_sign` evidence note "
                    "on the hermaphrodite muscle NMJs."
                ),
                frozenset({"muscle"}),
            )
            # Male muscle NMJ counterpart (#116): the SAME sex-neutral curated muscle substrate
            # (body-wall/pharyngeal/enteric receptors are not known to be dimorphic), applied to the
            # male connectome's NMJs with male presynaptic NT. The male neuron pass excludes muscle
            # posts, so this pass owns the male NMJs; separate dataset keeps the two sexes distinct.
            predicted_sign_outcomes_muscle_male = _derive_signs(
                _MALE,
                muscle_ionotropic_expression_path,
                _FENYVES_SIGN_DATASET_MUSCLE_MALE,
                "Predicted neuromuscular-junction sign, muscle, male (Fenyves 2020 derivation)",
                (
                    "Predicted excitatory/inhibitory polarity of the MALE NEUROMUSCULAR JUNCTIONS onto "
                    "muscle (Cook et al. 2019 male connectome), derived in-build by the Fenyves et al. "
                    "2020 method (PLoS Comput Biol 16:e1007974): for pre->post, the presynaptic fast "
                    "transmitter (acetylcholine/glutamate/GABA; neuron-graph + Wang 2024 MALE dimorphic "
                    "NT) is matched to the ionotropic receptor genes the muscle expresses -- cation-only "
                    "-> excitatory, anion-only -> inhibitory, mixed -> complex (sign unset), none -> "
                    "unpredicted (sign unset). The postsynaptic substrate is the SAME curated muscle "
                    "receptor set as the hermaphrodite muscle layer (body-wall L-AChR/N-AChR + unc-49; "
                    "pharyngeal pm4/pm5 eat-2 + avr-15/glc-2; enteric exp-1/lgc-35): these complements "
                    "are not known to be sexually dimorphic, so the set is sex-neutral and only the "
                    "presynaptic male NT differs (see data/muscle-ionotropic-receptors). The "
                    "male-specific sex muscles (e.g. diagonal, gubernacular, spicule) have no curated "
                    "complement and stay unpredicted (follow-on). Provenance only: mints no "
                    "connections; records `sign` + a `predicted_sign` evidence note on the male "
                    "muscle NMJs."
                ),
                frozenset({"muscle"}),
            )

    # --- Neuropeptide NPP-GPCR pairs (optional): the 92 deorphanized pairs (mechanistic layer) ---
    # The pairs underlying the Ripoll-Sanchez neuropeptidergic edges. Per-edge attribution
    # (which pairs mediate each edge) is materialized to the viz projection, not RDF (145k rows).
    # The gene map (symbol -> WBGene) links pairs to Gene entities and keys the expression below.
    np_genes_map = {}
    if neuropeptide_genes_path:
        from celegans_connectome_kg.ingest.neuropeptide import read_neuropeptide_genes

        np_genes_map = read_neuropeptide_genes(neuropeptide_genes_path)

    neuropeptide_receptor_pairs = []
    if neuropeptide_pairs_path:
        from celegans_connectome_kg.ingest.neuropeptide import read_neuropeptide_pairs

        for p in read_neuropeptide_pairs(neuropeptide_pairs_path):
            lg = np_genes_map.get(p.ligand)
            gg = np_genes_map.get(p.gpcr)
            neuropeptide_receptor_pairs.append(
                dm.NeuropeptideReceptorPair(
                    id=f"cckg:nppair/{p.index}",
                    ligand=p.ligand,
                    gpcr=p.gpcr,
                    ligand_gene=lg.wbgene if lg else None,
                    gpcr_gene=gg.wbgene if gg else None,
                    ec50_nm=p.ec50_nm,
                    npp_family=p.npp_family or None,
                    gpcr_class=p.gpcr_class or None,
                )
            )

    # --- Per-neuron NPP/GPCR expression (optional): Ripoll-Sanchez CeNGEN threshold-4 substrate ---
    # With the pairs above, this lets the KG *derive* the neuropeptide network (source expresses a
    # ligand, target its cognate GPCR). Genes keyed by WBGene so the ones already in the graph
    # (Cook/innexin) are shared, not duplicated.
    if np_genes_map and neuropeptide_expression_path:
        from celegans_connectome_kg.ingest.neuropeptide import read_neuropeptide_expression

        records = read_neuropeptide_expression(neuropeptide_expression_path)
        datasets.append(
            dm.Dataset(
                id=_dataset_id(_NP_EXPRESSION_DATASET),
                name="Ripoll-Sanchez et al. 2023 NPP/GPCR expression (CeNGEN threshold 4)",
                description=(
                    "Per-neuron expression of the neuropeptide (NPP) and GPCR-receptor genes of the "
                    "predicted neuropeptidergic connectome, CeNGEN single-cell RNA-seq at threshold "
                    "4 (Ripoll-Sanchez et al. 2023, Neuron 111:3570-3589). With the NPP-GPCR pairs, "
                    "derives the network: source expresses a ligand, target its cognate GPCR."
                ),
                sex=_HERMAPHRODITE,
                life_stage="adult",
            )
        )
        np_genes, np_exprs, np_unmapped = _build_np_expression(dm, np_genes_map, records, cells)
        if np_unmapped:
            raise ValueError(f"neuropeptide-expression cells not in the connectome: {np_unmapped}")
        seen_gene_ids = {g.id for g in genes}
        genes += [g for g in np_genes if g.id not in seen_gene_ids]  # share the 12 existing genes
        gene_expressions += np_exprs

    # --- Monoamine-receptor pairs (optional): the 14 pairs underlying the monoamine connectome ---
    # Mechanistic layer, mirroring the neuropeptide one. Per-edge attribution (which pairs mediate
    # each edge) is materialized to the viz projection, not RDF. The receptor gene map (symbol ->
    # WBGene) links pairs to Gene entities and keys the receptor expression below.
    ma_genes_map = {}
    if monoamine_genes_path:
        from celegans_connectome_kg.ingest.monoamine import read_monoamine_genes

        ma_genes_map = read_monoamine_genes(monoamine_genes_path)

    monoamine_receptor_pairs = []
    if monoamine_pairs_path:
        from celegans_connectome_kg.ingest.monoamine import read_monoamine_pairs

        for p in read_monoamine_pairs(monoamine_pairs_path):
            rg = ma_genes_map.get(p.receptor)
            monoamine_receptor_pairs.append(
                dm.MonoamineReceptorPair(
                    id=f"cckg:mapair/{p.index}",
                    monoamine=p.monoamine,
                    monoamine_name=p.monoamine_name or None,
                    receptor=p.receptor,
                    receptor_gene=rg.wbgene if rg else None,
                )
            )

    # --- Per-neuron monoamine-receptor expression (optional): CeNGEN threshold-4 substrate ---
    # With the pairs above and the recovered producer identities, this is the receptor substrate
    # that derives the monoamine network (target expresses the source monoamine's cognate receptor).
    if ma_genes_map and monoamine_expression_path:
        from celegans_connectome_kg.ingest.monoamine import read_monoamine_expression

        records = read_monoamine_expression(monoamine_expression_path)
        datasets.append(
            dm.Dataset(
                id=_dataset_id(_MONOAMINE_EXPRESSION_DATASET),
                name="Ripoll-Sanchez et al. 2023 monoamine-receptor expression (CeNGEN threshold 4)",
                description=(
                    "Per-neuron expression of the 14 monoamine GPCR-receptor genes of the predicted "
                    "monoaminergic connectome, CeNGEN single-cell RNA-seq at threshold 4 (Ripoll-"
                    "Sanchez et al. 2023, Neuron 111:3570-3589; receptor pairs from Bentley et al. "
                    "2016). The receptor substrate that, with each source's monoamine, derives the "
                    "network: target expresses the source monoamine's cognate receptor."
                ),
                sex=_HERMAPHRODITE,
                life_stage="adult",
            )
        )
        ma_genes, ma_exprs, ma_unmapped = _build_np_expression(
            dm, ma_genes_map, records, cells, dataset=_MONOAMINE_EXPRESSION_DATASET
        )
        if ma_unmapped:
            raise ValueError(f"monoamine-expression cells not in the connectome: {ma_unmapped}")
        seen_gene_ids = {g.id for g in genes}
        genes += [g for g in ma_genes if g.id not in seen_gene_ids]
        gene_expressions += ma_exprs

    # --- Ionotropic (ligand-gated) monoamine receptors (optional) ---
    # The amine-gated Cys-loop channels (mod-1, lgc-40/50/52/53/54/55/56) directly opened by
    # serotonin/dopamine/tyramine/octopamine, from the SAME CeNGEN threshold-4 matrix as the
    # monoamine layer but NOT part of the Bentley GPCR network -- expression-only, so the KG carries
    # the full aminergic receptor repertoire (GPCR + ionotropic), not just its metabotropic half.
    if monoamine_ionotropic_genes_path and monoamine_ionotropic_expression_path:
        from celegans_connectome_kg.ingest.cengen import read_expression, read_gene_table

        mi_genes_map = read_gene_table(monoamine_ionotropic_genes_path)
        records = read_expression(monoamine_ionotropic_expression_path)
        datasets.append(
            dm.Dataset(
                id=_dataset_id(_MONOAMINE_IONOTROPIC_DATASET),
                name="CeNGEN ionotropic monoamine-receptor expression (threshold 4)",
                description=(
                    "Per-neuron expression of the ionotropic (ligand-gated) monoamine receptors -- "
                    "the amine-gated Cys-loop channels for serotonin/dopamine/tyramine/octopamine "
                    "(mod-1, lgc-40/50/52/53/54/55/56; Ranganathan 2000, Ringstad 2009, Morud 2021) "
                    "-- from CeNGEN single-cell RNA-seq at threshold 4 (Taylor et al. 2021, Cell "
                    "184:4329-4347). Not part of the monoamine GPCR network (Bentley et al. 2016); "
                    "expression-only, so the graph carries the full aminergic receptor repertoire."
                ),
                sex=_HERMAPHRODITE,
                life_stage="adult",
            )
        )
        mi_genes, mi_exprs, mi_unmapped = _build_np_expression(
            dm, mi_genes_map, records, cells, dataset=_MONOAMINE_IONOTROPIC_DATASET
        )
        if mi_unmapped:
            raise ValueError(f"monoamine-ionotropic cells not in the connectome: {mi_unmapped}")
        seen_gene_ids = {g.id for g in genes}
        genes += [g for g in mi_genes if g.id not in seen_gene_ids]
        gene_expressions += mi_exprs

    # --- Morillo et al. 2025 male/herm neuropeptide expression ---
    # The male molecular counterpart to the already-ingested Cook 2019 male structural connectome,
    # in two layers kept at their native resolution (never pooled with CeNGEN): Phase A ligands
    # (mmc8, per-neuron) and Phase B NPP-GPCR receptors (mmc12, cluster-level). Each layer is one
    # sex-tagged dataset per sex; class columns expand to member cells, merged/non-neuronal columns
    # drop, and continuous SCT values are binarized at the layer's own CeNGEN-calibrated cutoff.
    from celegans_connectome_kg.ingest.cengen import read_expression, read_gene_table

    # Serial-homolog grouping label -> member cell names (ontology-confirmed single classes: rays,
    # IL2, CP, VC). The build expands these to their members with a distinct ``grouped`` confidence.
    morillo_groupings: dict[str, list[str]] = {}
    if morillo_groupings_path and Path(morillo_groupings_path).exists():
        import csv as _csv

        with open(morillo_groupings_path, newline="") as _f:
            for _r in _csv.DictReader(_f):
                morillo_groupings[_r["label"].strip()] = _r["members"].split()

    seen_gene_ids = {g.id for g in genes}
    #: (genes_path, herm_path, male_path, herm_ds, male_ds, gene_kind, source_blurb, cutoff)
    _MORILLO_LAYERS = (
        (
            morillo_genes_path,
            morillo_herm_expression_path,
            morillo_male_expression_path,
            _MORILLO_HERM_DATASET,
            _MORILLO_MALE_DATASET,
            "neuropeptide (FLP/NLP/INS) ligand",
            "supplement mmc8 (sex-shared SCT, per-neuron)",
            "T=0.2526",
        ),
        (
            morillo_receptor_genes_path,
            morillo_herm_receptor_expression_path,
            morillo_male_receptor_expression_path,
            _MORILLO_HERM_RECEPTOR_DATASET,
            _MORILLO_MALE_RECEPTOR_DATASET,
            "neuropeptide-receptor (NPP-GPCR)",
            "supplement mmc12 (genome-wide, cluster-level)",
            "T=0.0491",
        ),
    )
    for genes_path, herm_path, male_path, herm_ds, male_ds, kind, blurb, cutoff in _MORILLO_LAYERS:
        if not genes_path or not (herm_path or male_path):
            continue
        mo_genes_map = read_gene_table(genes_path)
        for ds, sex, path, sexword in (
            (herm_ds, _HERMAPHRODITE, herm_path, "hermaphrodite"),
            (male_ds, _MALE, male_path, "male"),
        ):
            if not path:
                continue
            recs = read_expression(path)
            mo_genes, mo_exprs, mo_unmapped = _build_morillo_expression(
                dm, mo_genes_map, recs, cells, sex, ds, morillo_groupings
            )
            if mo_unmapped:
                raise ValueError(
                    f"Morillo {sexword} {kind} labels not in the connectome: {mo_unmapped}"
                )
            datasets.append(
                dm.Dataset(
                    id=_dataset_id(ds),
                    name=f"Morillo 2025 {kind} expression ({sexword})",
                    description=(
                        f"Per-neuron {kind} expression in the adult {sexword}, from the Morillo et "
                        "al. 2025 single-nucleus RNA-seq atlas (Cell Reports, PMID 40682776; "
                        f"doi:10.1016/j.celrep.2025.116016), {blurb}. Continuous SCT values binarized "
                        f"at a CeNGEN threshold-4-calibrated cutoff ({cutoff}); distinct-type merged "
                        "clusters and non-neuronal columns dropped, class columns expanded to member "
                        "cells, and serial-homolog groupings (rays, IL2, CP, VC) expanded to members "
                        "with a 'grouped' confidence."
                    ),
                    sex=sex,
                    life_stage="adult",
                )
            )
            genes += [g for g in mo_genes if g.id not in seen_gene_ids]
            seen_gene_ids.update(g.id for g in mo_genes)
            gene_expressions += mo_exprs

    # --- Male long-range neuropeptide connectome (DERIVED, not vendored) ---
    # The first male neuropeptidergic connectome. Ripoll-Sanchez 2023 published only a hermaphrodite
    # network (read as vendored matrices above); Morillo 2025 published male expression but no
    # connectome. CIRCE closes that gap by applying the SAME long-range method -- source expresses an
    # NPP ligand, target its cognate GPCR, over the 92 Beets-2023 deorphanized pairs, with no
    # anatomical gating -- to the Morillo male ligand + receptor layers just built. The engine
    # (derive_neuropeptide_edges) reproduces Ripoll's published 53,558-edge herm network exactly from
    # CIRCE's own Ripoll expression, so this is the validated method on male data, not a new one.
    # Derived in-build from the GeneExpression above, so it regenerates from source (no male matrix to
    # drift); only pairs whose ligand AND receptor are present in the male atlas contribute edges.
    if (
        np_genes_map
        and neuropeptide_pairs_path
        and morillo_male_expression_path
        and morillo_male_receptor_expression_path
    ):
        from celegans_connectome_kg.ingest.neuropeptide import (
            derive_neuropeptide_edges,
            read_neuropeptide_pairs,
        )

        male_lig: dict[str, set[str]] = defaultdict(set)
        male_rec: dict[str, set[str]] = defaultdict(set)
        male_lig_ds = _dataset_id(_MORILLO_MALE_DATASET)
        male_rec_ds = _dataset_id(_MORILLO_MALE_RECEPTOR_DATASET)
        for e in gene_expressions:
            wb = str(e.gene).split(":")[-1]
            name = str(e.cell)[len(CELL_PREFIX) :]
            if e.dataset == male_lig_ds:
                male_lig[wb].add(name)
            elif e.dataset == male_rec_ds:
                male_rec[wb].add(name)
        pairs_wb = [
            (
                np_genes_map[p.ligand].wbgene.split(":")[-1],
                np_genes_map[p.gpcr].wbgene.split(":")[-1],
            )
            for p in read_neuropeptide_pairs(neuropeptide_pairs_path)
            if p.ligand in np_genes_map and p.gpcr in np_genes_map
        ]
        male_np_edges = derive_neuropeptide_edges(male_lig, male_rec, pairs_wb)
        datasets.append(
            dm.Dataset(
                id=_dataset_id(_MORILLO_MALE_NP_LR_DATASET),
                name="Male long-range neuropeptide connectome (derived, Morillo 2025 x Beets 2023)",
                description=(
                    "Predicted male long-range neuropeptidergic connectome, the male counterpart to "
                    "the Ripoll-Sanchez et al. 2023 hermaphrodite network. DERIVED in-build (not "
                    "vendored): a directed edge source->target exists when the source expresses an "
                    "NPP ligand and the target its cognate GPCR for one of the 92 deorphanized "
                    "Beets et al. 2023 pairs (EC50 <= 500 nM), weight = number of such pairs, no "
                    "anatomical gating (long-range). Expression is the Morillo et al. 2025 male "
                    "single-nucleus atlas (ligands mmc8, receptors mmc12), binarized at the "
                    "CeNGEN-calibrated cutoffs. The derivation engine reproduces Ripoll's published "
                    "53,558-edge herm network exactly from CIRCE's Ripoll expression. Predicted, not "
                    "observed synapses; only pairs present in the male atlas contribute."
                ),
                sex=_MALE,
                life_stage="adult",
            )
        )
        for (pre, post), weight in sorted(male_np_edges.items()):
            connections.append(
                dm.Connection(
                    id=_connection_id(_MORILLO_MALE_NP_LR_DATASET, pre, post, "neuropeptidergic"),
                    pre=_cell_id(pre),
                    post=_cell_id(post),
                    connection_type="neuropeptidergic",
                    weight=float(weight),
                    dataset=_dataset_id(_MORILLO_MALE_NP_LR_DATASET),
                    evidence=[
                        dm.Evidence(
                            evidence_type="aggregated_weight",
                            dataset=_dataset_id(_MORILLO_MALE_NP_LR_DATASET),
                            value=str(weight),
                        )
                    ],
                )
            )

    # --- Part D D2: end-organ ⇄ neuron long-range neuropeptide connectome (DERIVED, not vendored) ---
    # Extends the predicted neuropeptide connectome to end organs by running the SAME engine
    # (derive_neuropeptide_edges) over CeNGEN neurons (unchanged) + the Ghaddar 2023 whole-body atlas
    # tissue-group substrate, over the 92 Beets pairs. Two cutoffs ship as a sensitivity pair; the
    # neuron↔neuron sub-block reproduces Ripoll's published long-range network exactly (so only the
    # end-organ-involving edges are minted here, never duplicating Ripoll). See proposal §D2 and
    # analysis/partd_endorgan_neuropeptide/.
    if ghaddar_atlas_path and np_genes_map and neuropeptide_pairs_path:
        from celegans_connectome_kg.ingest.ghaddar_atlas import (
            END_ORGAN_TISSUES,
            derive_endorgan_expression,
            read_atlas_rows,
        )
        from celegans_connectome_kg.ingest.neuropeptide import (
            derive_neuropeptide_edges,
            read_neuropeptide_pairs,
        )

        atlas_rows = read_atlas_rows(ghaddar_atlas_path)
        for t in END_ORGAN_TISSUES:  # mint the end-organ tissue cells that don't already exist
            if not t.reuse:
                cells.append(
                    dm.Cell(
                        id=_cell_id(t.cell_name),
                        name=t.cell_name,
                        cell_type=_cell_kind_from_wbbt(t.wbbt_id, kind_label, kind_parents),
                        anatomy=t.wbbt_id,
                        cell_class=_wbbt_class(t.cell_name, t.wbbt_id, kind_label, kind_parents),
                        sexes=[_HERMAPHRODITE],
                    )
                )
        endorgan_names = {t.cell_name for t in END_ORGAN_TISSUES}

        np_expr_ds = _dataset_id(_NP_EXPRESSION_DATASET)
        neuron_expr: dict[str, set[str]] = defaultdict(set)
        for e in gene_expressions:
            if e.dataset == np_expr_ds:
                neuron_expr[str(e.gene).split(":")[-1]].add(str(e.cell)[len(CELL_PREFIX) :])
        pairs_wb = [
            (
                np_genes_map[p.ligand].wbgene.split(":")[-1],
                np_genes_map[p.gpcr].wbgene.split(":")[-1],
            )
            for p in read_neuropeptide_pairs(neuropeptide_pairs_path)
            if p.ligand in np_genes_map and p.gpcr in np_genes_map
        ]
        np_gene_wbs = {g for pair in pairs_wb for g in pair}

        for ci, (cutoff, ds_name) in enumerate(_ENDORGAN_NP_LR_DATASETS):
            eo = derive_endorgan_expression(atlas_rows, cutoff)  # cell -> {(symbol, bare-wb)}
            combined: dict[str, set[str]] = {k: set(v) for k, v in neuron_expr.items()}
            for cell_name, pairset in eo.items():
                for _sym, wb in pairset:
                    combined.setdefault(wb, set()).add(cell_name)
            edges = derive_neuropeptide_edges(combined, combined, pairs_wb)
            eo_edges = {
                k: w for k, w in edges.items() if k[0] in endorgan_names or k[1] in endorgan_names
            }
            datasets.append(
                dm.Dataset(
                    id=_dataset_id(ds_name),
                    name=(
                        "End-organ long-range neuropeptide connectome "
                        f"(derived, Ghaddar 2023 atlas x Beets 2023; ≥{cutoff:g}% cells)"
                    ),
                    description=(
                        "Predicted end-organ ⇄ neuron long-range neuropeptidergic connectome. DERIVED "
                        "in-build: a directed edge source->target exists when the source expresses an "
                        "NPP ligand and the target its cognate GPCR for one of the 92 Beets et al. "
                        "2023 pairs, no anatomical gating (long-range), by the same engine that "
                        "reproduces Ripoll's hermaphrodite network exactly. Neurons are CeNGEN "
                        "threshold-4 (unchanged); end organs are the Ghaddar et al. 2023 whole-body "
                        "atlas, pooled to WBbt-grounded tissue groups and binarised at "
                        f"≥{cutoff:g}% of cells expressing (authors' count>=1 definition). Only edges "
                        "touching an end organ are minted (neuron↔neuron stays in the Ripoll "
                        "datasets). Shipped as a sensitivity pair (2% permissive / 5% CeNGEN-"
                        "calibrated). Predicted, not observed; conservative lower bound."
                    ),
                    sex=_HERMAPHRODITE,
                    life_stage="adult",
                )
            )
            for (pre, post), weight in sorted(eo_edges.items()):
                connections.append(
                    dm.Connection(
                        id=_connection_id(ds_name, pre, post, "neuropeptidergic"),
                        pre=_cell_id(pre),
                        post=_cell_id(post),
                        connection_type="neuropeptidergic",
                        weight=float(weight),
                        dataset=_dataset_id(ds_name),
                        evidence=[
                            dm.Evidence(
                                evidence_type="aggregated_weight",
                                dataset=_dataset_id(ds_name),
                                value=str(weight),
                            )
                        ],
                    )
                )
            if (
                ci == 0
            ):  # record the end-organ substrate (permissive cutoff) once, as GeneExpression
                datasets.append(
                    dm.Dataset(
                        id=_dataset_id(_ENDORGAN_EXPRESSION_DATASET),
                        name="End-organ NPP/GPCR expression (Ghaddar 2023 atlas, tissue groups)",
                        description=(
                            "Binarised NPP-ligand / GPCR expression for the curated end-organ tissue "
                            "groups, from the Ghaddar et al. 2023 whole-body adult-hermaphrodite atlas "
                            "(data/ghaddar-2023-whole-body/): a gene is expressed in a tissue when "
                            "≥2% of its pooled cells have count>=1 (authors' definition). The "
                            "non-neuronal substrate for the end-organ neuropeptide connectome."
                        ),
                        sex=_HERMAPHRODITE,
                        life_stage="adult",
                    )
                )
                for cell_name, pairset in sorted(eo.items()):
                    for sym, wb in sorted(pairset):
                        if wb not in np_gene_wbs:
                            continue
                        gene_expressions.append(
                            dm.GeneExpression(
                                id=f"cckg:expr/{_ENDORGAN_EXPRESSION_DATASET}.{cell_name}.{wb}",
                                cell=_cell_id(cell_name),
                                gene=f"WB:{wb}",
                                dataset=_dataset_id(_ENDORGAN_EXPRESSION_DATASET),
                                confidence="reported",
                            )
                        )

    # --- Part D D2c: monoamine end-organ targets (DERIVED) ---
    # The 19 aminergic neurons → end organs expressing a cognate monoamine GPCR. Asymmetric: monoamine
    # PRODUCTION is neuron-restricted (the canonical aminergic neurons), so end organs are targets
    # only. Same rule as the published monoamine network — edge source→target for monoamine m iff the
    # source produces m and the target expresses a receptor for m, weight = # such receptors — reusing
    # the 14 Bentley pairs and the validated producer→monoamine attribution (mechanistic/edge_pairs).
    # The end-organ substrate is the Ghaddar atlas monoamine-receptor expression at the same 2%/5%
    # cutoffs and tissue nodes as D2b (end-organ cells are minted by the NP block above). See proposal
    # §D2 and analysis/partd_endorgan_neuropeptide/.
    if ghaddar_atlas_path and monoamine_pairs_path and monoamine_edge_pairs_path:
        from celegans_connectome_kg.ingest.ghaddar_atlas import (
            END_ORGAN_TISSUES,
            derive_endorgan_expression,
            read_atlas_rows,
        )
        from celegans_connectome_kg.ingest.monoamine import (
            read_monoamine_edge_pairs,
            read_monoamine_pairs,
        )

        ma_rows = read_atlas_rows(ghaddar_atlas_path)
        ma_pairs = read_monoamine_pairs(monoamine_pairs_path)
        recmono = {p.receptor: p.monoamine for p in ma_pairs}  # receptor symbol -> monoamine
        pidx_mono = {p.index: p.monoamine for p in ma_pairs}
        # each aminergic producer -> the single monoamine it makes (validated attribution)
        producer_monoamine: dict[str, str] = {}
        for (src, _tgt), pidxs in read_monoamine_edge_pairs(monoamine_edge_pairs_path).items():
            if pidxs:
                producer_monoamine.setdefault(src, pidx_mono[pidxs[0]])
        ma_endorgan_names = {t.cell_name for t in END_ORGAN_TISSUES}
        existing_names = {c.name for c in cells}

        for mi, (cutoff, ds_name) in enumerate(_MONOAMINE_ENDORGAN_DATASETS):
            eo = derive_endorgan_expression(ma_rows, cutoff)  # cell -> {(symbol, bare-wb)}
            eo_recs = {  # end organ -> {(receptor symbol, bare-wb)} it expresses, cells that exist
                cell: {(sym, wb) for sym, wb in pairs if sym in recmono}
                for cell, pairs in eo.items()
                if cell in ma_endorgan_names and cell in existing_names
            }
            eo_recs = {c: s for c, s in eo_recs.items() if s}
            edges: dict[tuple[str, str], int] = {}
            for src, m in producer_monoamine.items():
                for cell, recs in eo_recs.items():
                    w = sum(1 for sym, _wb in recs if recmono[sym] == m)
                    if w:
                        edges[(src, cell)] = w
            datasets.append(
                dm.Dataset(
                    id=_dataset_id(ds_name),
                    name=(
                        "End-organ monoamine targets "
                        f"(derived, aminergic neurons x Ghaddar 2023 atlas; ≥{cutoff:g}% cells)"
                    ),
                    description=(
                        "Predicted monoaminergic signalling from the aminergic neurons to end organs. "
                        "DERIVED in-build: a directed edge neuron->end-organ exists when the neuron "
                        "produces a monoamine (serotonin/dopamine/octopamine/tyramine) and the end "
                        "organ expresses a cognate GPCR for one of the 14 Bentley et al. 2016 pairs; "
                        "weight = number of such receptors. Asymmetric by construction — monoamine "
                        "production is neuron-restricted, so end organs are targets only. Producer "
                        "identities are the validated attribution behind the Ripoll-Sanchez et al. "
                        "2023 monoamine connectome; end organs are the Ghaddar et al. 2023 whole-body "
                        "atlas pooled to WBbt-grounded tissue groups and binarised at "
                        f"≥{cutoff:g}% of cells expressing. Shipped as a sensitivity pair (2%/5%) "
                        "alongside the neuropeptide end-organ layer. Predicted, not observed; the "
                        "atlas is a conservative lower bound (monoamine GPCRs are largely neuronal)."
                    ),
                    sex=_HERMAPHRODITE,
                    life_stage="adult",
                )
            )
            for (pre, post), weight in sorted(edges.items()):
                connections.append(
                    dm.Connection(
                        id=_connection_id(ds_name, pre, post, "monoaminergic"),
                        pre=_cell_id(pre),
                        post=_cell_id(post),
                        connection_type="monoaminergic",
                        weight=float(weight),
                        dataset=_dataset_id(ds_name),
                        evidence=[
                            dm.Evidence(
                                evidence_type="aggregated_weight",
                                dataset=_dataset_id(ds_name),
                                value=str(weight),
                            )
                        ],
                    )
                )
            if (
                mi == 0
            ):  # record the end-organ monoamine-receptor substrate (permissive cutoff) once
                datasets.append(
                    dm.Dataset(
                        id=_dataset_id(_ENDORGAN_MONOAMINE_EXPRESSION_DATASET),
                        name="End-organ monoamine-receptor expression (Ghaddar 2023 atlas, tissue groups)",
                        description=(
                            "Binarised monoamine-GPCR expression for the end-organ tissue groups, from "
                            "the Ghaddar et al. 2023 whole-body adult-hermaphrodite atlas: a receptor "
                            "is expressed when ≥2% of a tissue's pooled cells have count>=1. The "
                            "target substrate for the monoamine end-organ layer."
                        ),
                        sex=_HERMAPHRODITE,
                        life_stage="adult",
                    )
                )
                for cell, recs in sorted(eo_recs.items()):
                    for sym, wb in sorted(recs):
                        gene_expressions.append(
                            dm.GeneExpression(
                                id=f"cckg:expr/{_ENDORGAN_MONOAMINE_EXPRESSION_DATASET}.{cell}.{wb}",
                                cell=_cell_id(cell),
                                gene=f"WB:{wb}",
                                dataset=_dataset_id(_ENDORGAN_MONOAMINE_EXPRESSION_DATASET),
                                confidence="reported",
                            )
                        )

    # --- Part D D3: curated non-GPCR growth-factor (IIS + TGF-beta) + mechanosensory edges ---
    # Hand-curated, literature-grounded ligand->receptor pairs and directed edges for axes that are
    # mechanistic rather than NPP x GPCR derivable (DAF-2 is an RTK; DAF-1/DAF-4/SMA-6 are TGF-beta
    # ser/thr kinases; TRP-4 is a mechanochannel) — invisible to the Beets map, so curated not derived.
    # See data/curated-growth-factor-tgfb/MANIFEST.md and analysis/partd_growth_factor_tgfb/.
    growth_factor_receptor_pairs: list = []
    if growth_factor_genes_path and growth_factor_pairs_path and growth_factor_edges_path:
        from celegans_connectome_kg.ingest.growth_factor import (
            read_growth_factor_edges,
            read_growth_factor_genes,
            read_growth_factor_pairs,
        )

        gf_genes = read_growth_factor_genes(growth_factor_genes_path)
        seen_gene_ids = {g.id for g in genes}
        for g in sorted(gf_genes.values(), key=lambda g: g.symbol):
            if g.wbgene not in seen_gene_ids:
                genes.append(dm.Gene(id=g.wbgene, symbol=g.symbol, category=g.category))
                seen_gene_ids.add(g.wbgene)

        existing_cell_names = {c.name for c in cells}  # mint the end-organ tissue nodes D3 reaches
        for name, wbbt in _D3_TISSUE_CELLS.items():
            if name not in existing_cell_names:
                cells.append(
                    dm.Cell(
                        id=_cell_id(name),
                        name=name,
                        cell_type=_cell_kind_from_wbbt(wbbt, kind_label, kind_parents),
                        anatomy=wbbt,
                        cell_class=_wbbt_class(name, wbbt, kind_label, kind_parents),
                        sexes=[_HERMAPHRODITE],
                    )
                )

        for p in read_growth_factor_pairs(growth_factor_pairs_path):
            growth_factor_receptor_pairs.append(
                dm.GrowthFactorReceptorPair(
                    id=f"cckg:gfpair/{p.pathway}.{p.ligand}.{p.receptor}",
                    ligand=p.ligand,
                    receptor=p.receptor,
                    ligand_gene=gf_genes[p.ligand].wbgene if p.ligand in gf_genes else None,
                    receptor_gene=gf_genes[p.receptor].wbgene if p.receptor in gf_genes else None,
                    pathway=p.pathway,
                    receptor_kind=p.receptor_kind,
                    ligand_role=p.ligand_role,
                    citation=p.citation,
                )
            )

        datasets.append(
            dm.Dataset(
                id=_dataset_id(_CURATED_GF_DATASET),
                name="Curated growth-factor signalling edges (IIS + TGF-beta; Part D D3)",
                description=(
                    "Hand-curated, literature-grounded non-GPCR growth-factor signalling edges: the "
                    "insulin/IGF pathway (insulin-like peptides -> the DAF-2 receptor tyrosine kinase) "
                    "and the two TGF-beta pathways — DAF-7 (dauer; -> DAF-1/DAF-4) and DBL-1 (BMP / "
                    "Sma-Mab; -> SMA-6/DAF-4). These receptors are not GPCRs, so the axes are invisible "
                    "to the Beets peptide-GPCR map and are curated, not derived. Each edge carries its "
                    "mediating pathway, ligand->receptor, and a primary citation. Predicted/curated "
                    "endocrine potential, not an observed synapse."
                ),
                sex=_HERMAPHRODITE,
                life_stage="adult",
            )
        )
        datasets.append(
            dm.Dataset(
                id=_dataset_id(_CURATED_MECHANO_DATASET),
                name="Curated mechanosensory / proprioceptive edges (Part D D3)",
                description=(
                    "Hand-curated, literature-grounded mechanosensory edges in which a neuron senses "
                    "the mechanical state of an end organ: body-wall-muscle stretch sensed by the DVA "
                    "stretch-receptor neuron through the TRP-4 channel (Li et al. 2006). Not a synapse."
                ),
                sex=_HERMAPHRODITE,
                life_stage="adult",
            )
        )

        for e in read_growth_factor_edges(growth_factor_edges_path):
            ds_name = _D3_CONNECTION_DATASET[e.connection_type]
            mediator = f"{e.ligand}->{e.receptor}" if e.ligand else e.receptor
            detail = f": {mediator}" if mediator else ""
            connections.append(
                dm.Connection(
                    id=_connection_id(ds_name, e.source, e.target, e.connection_type),
                    pre=_cell_id(e.source),
                    post=_cell_id(e.target),
                    connection_type=e.connection_type,
                    weight=1.0,
                    dataset=_dataset_id(ds_name),
                    evidence=[
                        dm.Evidence(
                            evidence_type="literature_curated",
                            dataset=_dataset_id(ds_name),
                            value=f"{e.pathway}{detail} ({e.citation})",
                        )
                    ],
                )
            )

    # --- Part D D4: curated male copulatory-circuit monoamine edges (male-specific) ---
    if curated_male_monoamine_edges_path:
        from celegans_connectome_kg.ingest.growth_factor import read_growth_factor_edges

        existing_cell_names = {
            c.name for c in cells
        }  # mint the two male end-organ nodes D4 reaches
        for name, wbbt in _D4_MALE_CELLS.items():
            if name not in existing_cell_names:
                cells.append(
                    dm.Cell(
                        id=_cell_id(name),
                        name=name,
                        cell_type=_cell_kind_from_wbbt(wbbt, kind_label, kind_parents),
                        anatomy=wbbt,
                        cell_class=_wbbt_class(name, wbbt, kind_label, kind_parents),
                        sexes=[_MALE],
                    )
                )

        datasets.append(
            dm.Dataset(
                id=_dataset_id(_CURATED_MALE_MONOAMINE_DATASET),
                name="Curated male copulatory-circuit monoamine edges (Part D D4)",
                description=(
                    "Hand-curated, literature-grounded monoaminergic edges of the male copulatory "
                    "circuit — the neuromodulatory layer the male EM wiring (Cook 2019) cannot see: "
                    "serotonergic CP motor neurons -> diagonal muscles (turning; Carnell 2005), "
                    "dopaminergic A-type ray neurons -> the PCB spicule circuit (Correa 2012), and the "
                    "non-neuronal dopaminergic spicule socket cells -> gonad for sperm release "
                    "(LeBoeuf 2014). Male, adult. Curated potential, not an observed synapse."
                ),
                sex=_MALE,
                life_stage="adult",
            )
        )

        ds_id = _dataset_id(_CURATED_MALE_MONOAMINE_DATASET)
        for e in read_growth_factor_edges(curated_male_monoamine_edges_path):
            mediator = f"{e.ligand}->{e.receptor}" if e.receptor else e.ligand
            connections.append(
                dm.Connection(
                    id=_connection_id(
                        _CURATED_MALE_MONOAMINE_DATASET, e.source, e.target, e.connection_type
                    ),
                    pre=_cell_id(e.source),
                    post=_cell_id(e.target),
                    connection_type=e.connection_type,
                    weight=1.0,
                    dataset=ds_id,
                    evidence=[
                        dm.Evidence(
                            evidence_type="literature_curated",
                            dataset=ds_id,
                            value=f"{e.pathway}: {mediator} ({e.citation})",
                        )
                    ],
                )
            )

    connectome = dm.Connectome(
        cells=cells,
        datasets=datasets,
        connections=connections,
        genes=genes,
        gene_expressions=gene_expressions,
        neurotransmitter_assignments=neurotransmitter_assignments,
        neuropeptide_receptor_pairs=neuropeptide_receptor_pairs,
        monoamine_receptor_pairs=monoamine_receptor_pairs,
        growth_factor_receptor_pairs=growth_factor_receptor_pairs,
    )
    stats = BuildStats(
        cells=len(cells),
        datasets=len(datasets),
        connections=len(connections),
        cells_with_anatomy=sum(1 for c in cells if c.anatomy),
        connections_by_type=dict(Counter(str(c.connection_type) for c in connections)),
        unknown_connection_cells=len(unknown_cells),
        cells_by_sex=dict(Counter("+".join(str(s) for s in c.sexes) or "none" for c in cells)),
        datasets_by_sex=dict(Counter(str(d.sex) for d in datasets)),
        genes=len(genes),
        gene_expressions=len(gene_expressions),
        neurotransmitter_assignments=len(neurotransmitter_assignments),
        predicted_synapse_signs=predicted_sign_outcomes,
        predicted_synapse_signs_male=predicted_sign_outcomes_male,
        predicted_synapse_signs_muscle=predicted_sign_outcomes_muscle,
        predicted_synapse_signs_muscle_male=predicted_sign_outcomes_muscle_male,
    )
    return connectome, stats
