"""Tests for the sex-aware assemble — Cook 2019 male + hermaphrodite merged [M5]."""

import re
from collections import Counter
from pathlib import Path

import pytest

from celegans_connectome_kg.build.assemble import assemble

REPO = Path(__file__).resolve().parents[1]
NG = REPO / "data" / "neuron-graph"
WBBT = REPO / "data" / "wbbt" / "wbbt.json"
CUR = REPO / "data" / "curation"
COOK_XLSX = (
    REPO
    / "data"
    / "cook-2019-connectome"
    / ("SI5_connectome_adjacency_matrices_corrected_2020.xlsx")
)
COOK_2020_EDGES = REPO / "data" / "cook-2020-pharynx" / "edges.csv"
GENE_EXPR_XLSX = REPO / "data" / "cook-2020-pharynx" / "SI6_gene_expression.xlsx"
GENE_MAP = REPO / "data" / "cook-2020-pharynx" / "si6_genes.csv"
BHATLA_I2 = REPO / "data" / "bhatla-2015-i2" / "i2_synapses.csv"
DAUER = REPO / "data" / "yim-2024-dauer" / "dauer_connections.csv"
LIFE_STAGE = CUR / "dataset_life_stage.csv"
NEUROTRANSMITTER = REPO / "data" / "wang-neurotransmitter-atlas" / "sex_neurotransmitters.csv"
ATLAS_ONLY = CUR / "atlas_only_cells.csv"


@pytest.fixture(scope="module")
def built():
    connectome, stats = assemble(
        NG,
        WBBT,
        curation_path=CUR / "anatomy_curation.csv",
        endpoint_cells_path=CUR / "connection_endpoint_cells.csv",
        nt_curation_path=CUR / "neurotransmitter_curation.csv",
        cook_xlsx_path=COOK_XLSX,
        cook_aliases_path=CUR / "cook_name_aliases.csv",
        cook_anatomy_path=CUR / "cook_anatomy_curation.csv",
        cook_2020_edges_path=COOK_2020_EDGES,
        bhatla_i2_path=BHATLA_I2,
        dauer_path=DAUER,
        life_stage_path=LIFE_STAGE,
        gene_expr_xlsx_path=GENE_EXPR_XLSX,
        gene_map_path=GENE_MAP,
        neurotransmitter_path=NEUROTRANSMITTER,
        atlas_only_cells_path=ATLAS_ONLY,
        innexin_expr_path=REPO / "data" / "bhattacharya-2019-innexin" / "innexin_expression.csv",
        innexin_gene_map_path=REPO / "data" / "bhattacharya-2019-innexin" / "innexin_genes.csv",
        neuropeptide_dir=REPO / "data" / "ripoll-2023-neuropeptide",
        neuropeptide_pairs_path=REPO
        / "data"
        / "ripoll-2023-neuropeptide"
        / "mechanistic"
        / "npp_gpcr_pairs.csv",
        neuropeptide_genes_path=REPO
        / "data"
        / "ripoll-2023-neuropeptide"
        / "mechanistic"
        / "np_genes.csv",
        neuropeptide_expression_path=REPO
        / "data"
        / "ripoll-2023-neuropeptide"
        / "mechanistic"
        / "np_gene_expression.csv",
        monoamine_network_path=REPO / "data" / "ripoll-2023-monoamine" / "monoamine_network.csv",
        monoamine_pairs_path=REPO / "data" / "ripoll-2023-monoamine" / "monoamine_pairs.csv",
        monoamine_genes_path=REPO
        / "data"
        / "ripoll-2023-monoamine"
        / "mechanistic"
        / "monoamine_receptor_genes.csv",
        monoamine_expression_path=REPO
        / "data"
        / "ripoll-2023-monoamine"
        / "mechanistic"
        / "monoamine_receptor_expression.csv",
        monoamine_edge_pairs_path=REPO
        / "data"
        / "ripoll-2023-monoamine"
        / "mechanistic"
        / "edge_pairs.csv",
        monoamine_ionotropic_genes_path=REPO
        / "data"
        / "cengen-monoamine-ionotropic"
        / "monoamine_ionotropic_genes.csv",
        monoamine_ionotropic_expression_path=REPO
        / "data"
        / "cengen-monoamine-ionotropic"
        / "monoamine_ionotropic_expression.csv",
        ionotropic_receptor_genes_path=REPO
        / "data"
        / "cengen-ionotropic-receptors"
        / "ionotropic_receptor_genes.csv",
        ionotropic_receptor_expression_path=REPO
        / "data"
        / "cengen-ionotropic-receptors"
        / "ionotropic_receptor_expression.csv",
        morillo_male_ionotropic_expression_path=REPO
        / "data"
        / "morillo-2025-male"
        / "morillo_male_ionotropic_receptor_expression.csv",
        muscle_ionotropic_expression_path=REPO
        / "data"
        / "muscle-ionotropic-receptors"
        / "muscle_ionotropic_receptor_expression.csv",
        morillo_genes_path=REPO / "data" / "morillo-2025-male" / "morillo_genes.csv",
        morillo_herm_expression_path=REPO
        / "data"
        / "morillo-2025-male"
        / "morillo_herm_expression.csv",
        morillo_male_expression_path=REPO
        / "data"
        / "morillo-2025-male"
        / "morillo_male_expression.csv",
        morillo_receptor_genes_path=REPO
        / "data"
        / "morillo-2025-male"
        / "morillo_receptor_genes.csv",
        morillo_herm_receptor_expression_path=REPO
        / "data"
        / "morillo-2025-male"
        / "morillo_herm_receptor_expression.csv",
        morillo_male_receptor_expression_path=REPO
        / "data"
        / "morillo-2025-male"
        / "morillo_male_receptor_expression.csv",
        morillo_groupings_path=REPO / "data" / "morillo-2025-male" / "morillo_groupings.csv",
        yim_contactome_path=REPO / "data" / "yim-2024-dauer" / "dauer_contactome.csv",
        brittin_l4_contactome_path=REPO / "data" / "brittin-2021-contactome" / "l4_contactome.csv",
        brittin_adult_contactome_path=REPO
        / "data"
        / "brittin-2021-contactome"
        / "adult_contactome.csv",
        ghaddar_atlas_path=REPO
        / "data"
        / "ghaddar-2023-whole-body"
        / "npp_gpcr_celltype_expression.csv",
        growth_factor_genes_path=REPO / "data" / "curated-growth-factor-tgfb" / "genes.csv",
        growth_factor_pairs_path=REPO
        / "data"
        / "curated-growth-factor-tgfb"
        / "ligand_receptor_pairs.csv",
        growth_factor_edges_path=REPO / "data" / "curated-growth-factor-tgfb" / "edges.csv",
        curated_male_monoamine_edges_path=REPO / "data" / "curated-male-monoamine" / "edges.csv",
    )
    return connectome, stats


def test_bhatla_i2_dataset(built) -> None:
    connectome, _ = built
    strip = lambda s: str(s).split("/")[-1]  # noqa: E731
    sex = {strip(d.id): str(d.sex) for d in connectome.datasets}
    assert sex.get("bhatla_2015_i2") == "hermaphrodite"
    bh = [c for c in connectome.connections if strip(c.dataset) == "bhatla_2015_i2"]
    assert len(bh) == 26
    assert {strip(c.pre) for c in bh} == {"I2L", "I2R"}
    # weight = EM sections; the heavily-weighted I2 -> pharyngeal-muscle edges are present
    edge = {(strip(c.pre), strip(c.post)): c.weight for c in bh}
    assert edge[("I2L", "pm3VL")] == 133.0
    assert any(strip(c.post).startswith("pm") for c in bh)


def test_kg_added_datasets_excluded_from_herm_projection(built) -> None:
    """The hermaphrodite viz projection is neuron-graph-native only: KG-added datasets
    (Cook 2019/2020, Bhatla 2015, Yim 2024 dauer) must not leak in, or their differing weight
    scales would contaminate the viz's complete/head/tail databases."""
    from celegans_connectome_kg.export.neuron_graph_json import connections_projection

    connectome, _ = built
    datasets = {d for c in connections_projection(connectome) for d in c["synapses"]}
    assert datasets  # projection is non-empty
    assert not any(d.startswith(("cook_", "bhatla_", "yim_", "ripoll_")) for d in datasets)
    assert all(d.startswith(("white_1986_", "witvliet_2020_", "randi_funconn_")) for d in datasets)


def test_neuropeptide_connectome(built) -> None:
    """Ripoll-Sanchez 2023 predicted neuropeptidergic connectome: three range-model datasets with a
    new connection type; directed, weighted by NPP-GPCR pathway count; over existing cells."""
    connectome, _ = built
    strip = lambda s: str(s).split("/")[-1]  # noqa: E731
    np = [c for c in connectome.connections if str(c.connection_type) == "neuropeptidergic"]
    from collections import Counter

    by_ds = Counter(strip(c.dataset) for c in np)
    assert by_ds == {
        "ripoll_2023_neuropeptide_sr": 31417,
        "ripoll_2023_neuropeptide_mr": 40425,
        "ripoll_2023_neuropeptide_lr": 53558,
        # the derived male connectome shares this connection type (see its own test below)
        "morillo_2025_male_neuropeptide_lr": 20189,
        # the derived end-organ connectome (Part D D2) shares it too (see its own test below)
        "circe_derived_neuropeptide_endorgan_lr_p2": 1281,
        "circe_derived_neuropeptide_endorgan_lr_p5": 557,
    }
    assert 1 <= min(c.weight for c in np) and max(c.weight for c in np) == 20
    # Ripoll range models are hermaphrodite / adult; names normalized (DA01 -> DA1)
    ds = {strip(d.id): d for d in connectome.datasets}
    for did in ("sr", "mr", "lr"):
        d = ds[f"ripoll_2023_neuropeptide_{did}"]
        assert str(d.sex) == "hermaphrodite" and str(d.life_stage) == "adult"
    assert str(ds["morillo_2025_male_neuropeptide_lr"].sex) == "male"
    cells = {strip(c.pre) for c in np} | {strip(c.post) for c in np}
    assert "DA1" in cells and {"DA01", "VD09", "VC06"}.isdisjoint(cells)  # padded names normalized


def test_endorgan_neuropeptide_connectome(built) -> None:
    """Part D D2: end-organ ⇄ neuron long-range neuropeptide connectome, DERIVED in-build from the
    Ghaddar 2023 whole-body atlas tissue-group substrate x the Beets pairs, shipped as a sensitivity
    pair at percent-cells cutoffs 2% and 5%. Only end-organ-involving edges are minted (neuron↔neuron
    stays in the Ripoll datasets); the stricter 5% network is nested in the permissive 2% one."""
    connectome, _ = built
    strip = lambda s: str(s).split("/")[-1]  # noqa: E731
    cells = {strip(c.id): c for c in connectome.cells}
    # the 7 curated end-organ tissue nodes: int + HMC reused, 5 minted, all WBbt-grounded
    endorgan = {
        "int",
        "HMC",
        "egg_laying_apparatus",
        "rectum",
        "GLR",
        "coelomocyte",
        "somatic_gonad",
    }
    for name, wbbt in [
        ("egg_laying_apparatus", "WBbt:0008587"),
        ("rectum", "WBbt:0005773"),
        ("GLR", "WBbt:0005176"),
        ("coelomocyte", "WBbt:0005751"),
        ("somatic_gonad", "WBbt:0005785"),
        ("int", "WBbt:0005772"),
        ("HMC", "WBbt:0004697"),
    ]:
        assert str(cells[name].anatomy) == wbbt

    edges = {
        "circe_derived_neuropeptide_endorgan_lr_p2": {},
        "circe_derived_neuropeptide_endorgan_lr_p5": {},
    }
    for c in connectome.connections:
        did = strip(c.dataset)
        if did in edges:
            assert str(c.connection_type) == "neuropeptidergic"
            edges[did][(strip(c.pre), strip(c.post))] = c.weight
    p2, p5 = (
        edges["circe_derived_neuropeptide_endorgan_lr_p2"],
        edges["circe_derived_neuropeptide_endorgan_lr_p5"],
    )
    assert len(p2) == 1281 and len(p5) == 557
    # every edge touches an end organ (never a pure neuron↔neuron edge -> no Ripoll duplication)
    assert all(pre in endorgan or post in endorgan for pre, post in p2)
    # end-organ -> neuron is the dominant mode (humoral feedback to the nervous system)
    e2n = sum(1 for pre, post in p2 if pre in endorgan and post not in endorgan)
    assert e2n == 966
    # the stricter cutoff is nested in the permissive one; an edge's weight (pair count) can only
    # drop as the end organ expresses fewer genes, never rise
    assert set(p5) <= set(p2) and all(p5[e] <= p2[e] for e in p5)

    ds = {strip(d.id): d for d in connectome.datasets}
    for did in (
        "circe_derived_neuropeptide_endorgan_lr_p2",
        "circe_derived_neuropeptide_endorgan_lr_p5",
    ):
        assert str(ds[did].sex) == "hermaphrodite" and str(ds[did].life_stage) == "adult"
    # the binarised end-organ substrate is recorded as GeneExpression
    ge = [
        g
        for g in connectome.gene_expressions
        if strip(g.dataset) == "ghaddar_2023_endorgan_expression"
    ]
    assert len(ge) == 28 and {strip(g.cell) for g in ge} <= endorgan


def test_endorgan_monoamine_targets(built) -> None:
    """Part D D2c: monoamine end-organ targets, DERIVED from the 19 aminergic neurons × the Ghaddar
    atlas end-organ monoamine-GPCR substrate (2%/5% sensitivity pair). Asymmetric — monoamine
    production is neuron-restricted, so every edge is neuron→end-organ; the network is thin because
    monoamine GPCRs are largely neuronal (a conservative atlas lower bound)."""
    connectome, _ = built
    strip = lambda s: str(s).split("/")[-1]  # noqa: E731
    endorgan = {
        "int",
        "HMC",
        "egg_laying_apparatus",
        "rectum",
        "GLR",
        "coelomocyte",
        "somatic_gonad",
    }
    cells = {strip(c.id) for c in connectome.cells}

    edges = {"circe_derived_monoamine_endorgan_p2": {}, "circe_derived_monoamine_endorgan_p5": {}}
    for c in connectome.connections:
        did = strip(c.dataset)
        if did in edges:
            assert str(c.connection_type) == "monoaminergic"
            edges[did][(strip(c.pre), strip(c.post))] = c.weight
    p2, p5 = (
        edges["circe_derived_monoamine_endorgan_p2"],
        edges["circe_derived_monoamine_endorgan_p5"],
    )
    assert len(p2) == 10 and len(p5) == 2
    # asymmetric: end organ is always the TARGET, the producer neuron the source (never reversed)
    for pre, post in p2:
        assert post in endorgan and pre not in endorgan and pre in cells
    # targets: GLR (dop-2, dopamine) + egg-laying apparatus (ser-3, octopamine) at 2%; only the
    # egg-laying apparatus (ser-3, 6% cells) survives 5% -> stricter cutoff nested in permissive
    assert {post for _, post in p2} == {"GLR", "egg_laying_apparatus"}
    assert {post for _, post in p5} == {"egg_laying_apparatus"}
    assert set(p5) <= set(p2)

    ds = {strip(d.id): d for d in connectome.datasets}
    for did in ("circe_derived_monoamine_endorgan_p2", "circe_derived_monoamine_endorgan_p5"):
        assert str(ds[did].sex) == "hermaphrodite" and str(ds[did].life_stage) == "adult"
    ge = {
        (strip(g.cell), strip(g.gene))
        for g in connectome.gene_expressions
        if strip(g.dataset) == "ghaddar_2023_endorgan_monoamine_expression"
    }
    assert ge == {("GLR", "WB:WBGene00001053"), ("egg_laying_apparatus", "WB:WBGene00004778")}


def test_growth_factor_tgfb_curated(built) -> None:
    """Part D D3: curated non-GPCR growth-factor (IIS + TGF-beta) + mechanosensory edges. The receptors
    are RTK / TGF-beta ser-thr kinases / a mechanochannel — invisible to the Beets GPCR map, so
    curated from primary literature, not derived."""
    connectome, _ = built
    strip = lambda s: str(s).split("/")[-1]  # noqa: E731

    # curated ligand->receptor pairs as KG entities, with WBGene-resolved join keys
    pairs = connectome.growth_factor_receptor_pairs
    assert len(pairs) == 16
    assert Counter(p.pathway for p in pairs) == {
        "IIS": 12,
        "TGF-beta-dauer": 2,
        "TGF-beta-bmp": 2,
    }
    assert all(p.ligand_gene and p.receptor_gene for p in pairs)  # grounded
    assert all(str(p.receptor) == "daf-2" for p in pairs if p.pathway == "IIS")
    roles = {p.ligand: p.ligand_role for p in pairs if p.pathway == "IIS"}
    assert roles["ins-6"] == "agonist" and roles["ins-1"] == "antagonist"

    # the two end-organ tissue nodes these edges reach are minted + WBbt-grounded
    cells = {strip(c.id): c for c in connectome.cells}
    assert str(cells["hyp7"].anatomy) == "WBbt:0005734"
    assert str(cells["body_wall_muscle"].anatomy) == "WBbt:0005813"

    ne = [c for c in connectome.connections if str(c.connection_type) == "neuroendocrine"]
    me = [c for c in connectome.connections if str(c.connection_type) == "mechanosensory"]
    # D3 (90 ne + 1 me) plus the D3+ deepening set (25 ne + 20 me)
    assert len(ne) == 115 and len(me) == 21
    assert all(strip(c.dataset) == "curated_rtk_tgfb" for c in ne)
    assert all(strip(c.dataset) == "curated_mechanosensory" for c in me)
    # every edge cites a primary reference
    assert all(
        c.evidence and str(c.evidence[0].evidence_type) == "literature_curated" for c in ne + me
    )

    edges = {(strip(c.pre), strip(c.post)) for c in ne}
    assert ("ASIL", "ASJL") in edges  # IIS INS-6 relay (Cornils 2011)
    assert ("ASIR", "RIML") in edges  # DAF-7 dauer/growth (Greer 2008)
    # DBL-1/BMP from all 39 ventral-cord motor neurons -> hyp7 (body size) and -> intestine (immunity)
    vnc = {n for n in cells if re.match(r"^(DA|DB|VA|VB)\d+$", n)}
    assert len(vnc) == 39
    assert all((v, "hyp7") in edges and (v, "int") in edges for v in vnc)
    me_edges = {(strip(c.pre), strip(c.post)) for c in me}
    assert ("body_wall_muscle", "DVA") in me_edges  # the original proprioceptive edge (Li 2006)

    # the receptor/ligand genes are added as grounded Gene nodes
    syms = {g.symbol for g in connectome.genes}
    assert {"daf-2", "daf-7", "dbl-1", "sma-6", "trp-4", "ins-6"} <= syms


def test_growth_factor_d3_plus_deepening(built) -> None:
    """Part D D3+: deeper cell-resolved IIS / TGF-beta / proprioceptive edges beyond the conservative
    D3 first cut (all endpoints pre-grounded; reuses the D3 pairs + machinery)."""
    connectome, _ = built
    strip = lambda s: str(s).split("/")[-1]  # noqa: E731
    ne = {
        (strip(c.pre), strip(c.post)): c.evidence[0].value
        for c in connectome.connections
        if str(c.connection_type) == "neuroendocrine"
    }
    me = {
        (strip(c.pre), strip(c.post))
        for c in connectome.connections
        if str(c.connection_type) == "mechanosensory"
    }

    # IIS deepening
    assert "ins-7" in ne[("URXL", "RIAL")]  # URX -> RIA antagonist (Chen 2013)
    assert "ins-1" in ne[("AIAL", "ASER")]  # AIA -> ASER DAF-2c (Tomioka 2022)
    assert ne[("ASIL", "int")].startswith(
        "IIS: ins-4/ins-6/daf-28"
    )  # amphid -> intestine (Hung 2014)
    # TGF-beta deepening: ASJ is a NEW daf-7 source; M4->g1 pharyngeal; AVA->hyp7 BMP
    assert ("ASJL", "RICR") in ne and "daf-7" in ne[("ASJL", "RICR")]  # Meisel 2014
    assert "dbl-1" in ne[("M4", "g1")]  # Ramakrishnan 2014
    assert "dbl-1" in ne[("AVAL", "hyp7")]  # Zhang 2012
    # proprioceptive deepening: body-wall muscle -> all 18 B-type motor neurons + PVD
    bmn = {(s, t) for (s, t) in me if s == "body_wall_muscle" and re.match(r"^[DV]B\d+$", t)}
    assert len(bmn) == 18  # Wen 2012
    assert ("body_wall_muscle", "PVDL") in me and ("body_wall_muscle", "PVDR") in me  # Tao 2019
    assert "mec-10" in {g.symbol for g in connectome.genes}  # DEG/ENaC channel grounded


def test_male_monoamine_curated(built) -> None:
    """Part D D4: curated male copulatory-circuit monoamine edges — the neuromodulatory layer the male
    EM wiring can't see. Male-specific, curated (monoamine production is cell-restricted), KG-only."""
    connectome, _ = built
    strip = lambda s: str(s).split("/")[-1]  # noqa: E731
    cells = {strip(c.id): c for c in connectome.cells}

    # the two male end-organ nodes are minted + WBbt-grounded + male-sexed
    assert str(cells["diagonal_muscle"].anatomy) == "WBbt:0005815"
    assert str(cells["spicule_socket"].anatomy) == "WBbt:0005309"
    for n in ("diagonal_muscle", "spicule_socket"):
        assert [strip(s) for s in cells[n].sexes] == ["male"]

    d4 = [c for c in connectome.connections if strip(c.dataset) == "curated_male_monoamine"]
    assert len(d4) == 19
    assert all(str(c.connection_type) == "monoaminergic" for c in d4)
    assert all(c.evidence and str(c.evidence[0].evidence_type) == "literature_curated" for c in d4)
    edges = {(strip(c.pre), strip(c.post)) for c in d4}
    # serotonergic CP -> diagonal muscle (turning; Carnell 2005): all 6 CP neurons
    assert all((f"CP{i}", "diagonal_muscle") in edges for i in range(1, 7))
    # dopaminergic A-type ray neurons -> PCB (Correa 2012)
    assert ("R5AL", "PCBL") in edges and ("R9AR", "PCBR") in edges
    # non-neuronal dopaminergic spicule socket -> gonad for sperm release (LeBoeuf 2014)
    assert ("spicule_socket", "gonad") in edges
    cp = next(c for c in d4 if strip(c.pre) == "CP1")
    assert "serotonin->ser-1" in cp.evidence[0].value

    # the curated male layer must NOT leak into the hermaphrodite monoamine viz projections
    from celegans_connectome_kg.export.neuron_graph_json import (
        monoamine_cells_projection,
        monoamine_connections_projection,
    )

    assert len(monoamine_connections_projection(connectome)) == 2881  # unchanged
    viz_cells = {c["name"] for c in monoamine_cells_projection(connectome)}
    assert not (viz_cells & {"diagonal_muscle", "spicule_socket", "CP1", "PCBL"})


def test_neuropeptide_in_viz_kg_connections(built) -> None:
    """The cell-info KG connectivity map is comprehensive ("all partners across every dataset"),
    so the predicted neuropeptide network is included, under directional npo/npi relations."""
    from celegans_connectome_kg.export.neuron_graph_json import kg_connections_map

    connectome, _ = built
    m = kg_connections_map(connectome)
    assert any(d.startswith("ripoll_") for d in m["datasets"])
    # At least one class carries a predicted-neuropeptide out or in relation.
    assert any("npo" in rels or "npi" in rels for rels in m["conn"].values())


def test_functional_connections_are_signed(built) -> None:
    """Randi 2023 functional connectivity is signed (excitation/inhibition). CIRCE stores the
    magnitude in a non-negative `weight` and the direction of effect in an explicit `sign`
    (excitatory/inhibitory). Only functional connections carry a sign; the viz projections
    reconstruct the original signed value so nothing downstream changes."""
    connectome, _ = built

    functional = [c for c in connectome.connections if str(c.connection_type) == "functional"]
    assert functional
    # weight is the non-negative magnitude for EVERY connection type now
    assert all(c.weight >= 0 for c in connectome.connections)
    # every functional edge has a measured sign
    assert all(str(c.sign) in ("excitatory", "inhibitory") for c in functional)
    # a sign is carried only by functional (measured) and chemical (predicted, Part C) edges --
    # never gap_junction / neuropeptidergic / monoaminergic / adjacency
    assert all(
        c.sign is None
        for c in connectome.connections
        if str(c.connection_type) not in ("functional", "chemical")
    )
    exc = sum(1 for c in functional if str(c.sign) == "excitatory")
    inh = sum(1 for c in functional if str(c.sign) == "inhibitory")
    assert exc == 1239 and inh == 244

    # the viz cell-info projection reconstructs the signed value (inhibitory -> negative)
    from celegans_connectome_kg.export.neuron_graph_json import kg_connections_map

    m = kg_connections_map(connectome)
    assert m["conn"]["ADA"]["fo"]["AWA"]  # a known ADA->AWA inhibitory functional edge
    assert any(v < 0 for v in m["conn"]["ADA"]["fo"]["AWA"].values())


def test_predicted_chemical_sign(built) -> None:
    """Part C: chemical synapses carry a *predicted* sign (Fenyves 2020 derivation) -- presynaptic
    fast transmitter x postsynaptic ionotropic receptor expression. Provenance-only dataset: it
    mints no connections, it writes `sign` + a `predicted_sign` evidence note on the hermaphrodite
    (non-dauer) chemical connections.

    NOTE on the numbers: this dataset covers synapses onto neurons + other non-muscle cells; NMJs
    onto muscle are signed from the curated body-wall-muscle substrate (test below), so they are NOT
    in this tally. Coverage here is still below Fenyves' ~73% and "complex" far above, because
    (a) non-muscle non-neuron targets (glia, etc.) and threshold-4 neurons lacking a matched
    receptor fall to unpredicted, and
    (b) current CeNGEN threshold-4 calls the anion channels (avr-14, lgc-47/38, unc-49) broadly, so
    many neurons co-express cation+anion receptors (-> complex). That divergence is a data
    coverage/vintage effect decomposed in the increment-4 validation (and the binary raw rule
    over-calls complex vs a quantitative receptor-ratio view), not an engine error; these assertions
    lock the deterministic build, not a biological headline. (ggr-1/ggr-2/lgc-57/58 and ggr-3/lgc-56
    were corrected off GABA per Hardege 2023 / Morud 2021 and are excluded here as extra-synaptic /
    monoamine — see the ionotropic-receptors MANIFEST.)"""
    connectome, stats = built
    strip = lambda s: str(s).split("/")[-1]  # noqa: E731

    # provenance-only dataset: present, hermaphrodite, and owns NO connections
    ds = {strip(d.id): d for d in connectome.datasets}
    assert "fenyves_derived_synapse_sign" in ds
    assert str(ds["fenyves_derived_synapse_sign"].sex) == "hermaphrodite"
    assert not [
        c for c in connectome.connections if strip(c.dataset) == "fenyves_derived_synapse_sign"
    ]

    def outcome(conn):
        for e in conn.evidence:
            if strip(e.dataset) == "fenyves_derived_synapse_sign":
                return str(e.value)
        return None

    # sign is set iff the predicted outcome is excitatory/inhibitory; complex/unpredicted unset
    for c in connectome.connections:
        o = outcome(c)
        if o is None:
            continue
        assert str(c.connection_type) == "chemical"
        if o in ("excitatory", "inhibitory"):
            assert str(c.sign) == o
        else:
            assert o in ("complex", "unpredicted") and c.sign is None

    # only hermaphrodite, non-dauer chemical connections are annotated
    annotated_ds = {strip(c.dataset) for c in connectome.connections if outcome(c)}
    assert "cook_2019_male" not in annotated_ds
    assert "yim_2024_dauer" not in annotated_ds
    assert "cook_2019_hermaphrodite" in annotated_ds

    # deterministic outcome tally on Fenyves' own target connectome (WormWiring = Cook 2019 herm)
    cook = Counter(
        outcome(c)
        for c in connectome.connections
        if strip(c.dataset) == "cook_2019_hermaphrodite" and outcome(c)
    )
    # muscle NMJs now live in fenyves_derived_synapse_sign_muscle, so the ~1,000 cook herm NMJs
    # that were "unpredicted" here (CeNGEN has no muscle) have moved out -> unpredicted 1296 -> 296.
    # exc/inh/complex (purely neuron->neuron) are unchanged.
    assert dict(cook) == {
        "excitatory": 704,
        "inhibitory": 452,
        "complex": 1842,
        "unpredicted": 296,
    }
    assert stats.predicted_synapse_signs == {
        "excitatory": 3299,
        "inhibitory": 2456,
        "complex": 8983,
        "unpredicted": 1333,
    }

    # textbook spot-checks (cook_2019_hermaphrodite):
    sign = {
        (strip(c.pre), strip(c.post)): str(c.sign)
        for c in connectome.connections
        if strip(c.dataset) == "cook_2019_hermaphrodite" and str(c.connection_type) == "chemical"
    }
    # AVA (cholinergic command interneuron) -> VA motor neuron: excitatory (cation nAChR). The
    # choline/ACh anion channel lgc-57 (ggr-1) VA1 also expresses is extrasynaptic (Hardege 2023 GFP),
    # so it is excluded and does not flip this wired synapse to complex -- see the Part C README.
    assert sign[("AVAL", "VA1")] == "excitatory"
    # RIS (GABAergic sleep neuron; NT code "bg" -> betaine dropped, GABA kept) -> AVE: inhibitory
    assert sign[("RIS", "AVEL")] == "inhibitory"


def test_predicted_chemical_sign_male(built) -> None:
    """Part C male follow-on (#110, increment 2): the SAME engine run on the male connectome
    (Cook 2019 male) x male ionotropic-receptor expression (Morillo 2025 mmc12, prevalence-matched
    cutoff -- CeNGEN is hermaphrodite-only), with presynaptic NT refined by Wang 2024's MALE
    dimorphic calls. A separate provenance-only dataset (`fenyves_derived_synapse_sign_male`) so the
    two sexes' predicted signs never mix.

    This is a genuine prediction (no male signed connectome exists to validate against). The low
    definite coverage / high `unpredicted` is expected: Morillo male expression is sparser than
    CeNGEN and many male-specific neurons have no receptor call -- quantified in increment 3, not an
    engine error. Like the hermaphrodite neuron pass, this pass EXCLUDES muscle posts: male NMJs onto
    body-wall muscle are signed from the curated BWM substrate (`fenyves_derived_synapse_sign_muscle_male`,
    test below), so they no longer swell this dataset's `unpredicted` bucket. These assertions lock the
    deterministic build."""
    connectome, stats = built
    strip = lambda s: str(s).split("/")[-1]  # noqa: E731
    DS = "fenyves_derived_synapse_sign_male"

    # provenance-only dataset: present, male, owns NO connections
    ds = {strip(d.id): d for d in connectome.datasets}
    assert DS in ds
    assert str(ds[DS].sex) == "male"
    assert not [c for c in connectome.connections if strip(c.dataset) == DS]

    def outcome(conn):
        for e in conn.evidence:
            if strip(e.dataset) == DS:
                return str(e.value)
        return None

    # sign set iff excitatory/inhibitory; complex/unpredicted leave it unset; only male chemical
    for c in connectome.connections:
        o = outcome(c)
        if o is None:
            continue
        assert str(c.connection_type) == "chemical"
        if o in ("excitatory", "inhibitory"):
            assert str(c.sign) == o
        else:
            assert o in ("complex", "unpredicted") and c.sign is None

    # male signs annotate only cook_2019_male (never the hermaphrodite datasets)
    annotated_ds = {strip(c.dataset) for c in connectome.connections if outcome(c)}
    assert annotated_ds == {"cook_2019_male"}

    # deterministic outcome tally (Cook 2019 male; raw E:I ~= 0.9, far more unpredicted than herm).
    # exc/inh/complex are frozen vs increment 2; only `unpredicted` fell (3499 -> 2416) when the male
    # body-wall-muscle NMJs moved to the curated male muscle substrate (they were all unpredicted here
    # because Morillo profiles neurons only).
    tally = Counter(outcome(c) for c in connectome.connections if outcome(c))
    assert dict(tally) == {
        "excitatory": 229,
        "inhibitory": 255,
        "complex": 700,
        "unpredicted": 2416,
    }
    assert stats.predicted_synapse_signs_male == dict(tally)

    # textbook spot-check: RIS (GABAergic) -> AVE is inhibitory in the male substrate too. (AVA->VA1
    # is `unpredicted` in male -- VA1 has no Morillo male receptor call at this cutoff, a coverage
    # difference from CeNGEN, not an engine difference.)
    sign = {
        (strip(c.pre), strip(c.post)): str(c.sign)
        for c in connectome.connections
        if strip(c.dataset) == "cook_2019_male" and str(c.connection_type) == "chemical"
    }
    assert sign[("RIS", "AVEL")] == "inhibitory"


def test_predicted_chemical_sign_muscle(built) -> None:
    """Part D (#116): the SAME engine run on the hermaphrodite NMJs onto muscle x a CURATED muscle
    ionotropic-receptor substrate (CeNGEN/Morillo are neurons-only). A separate provenance-only
    dataset (`fenyves_derived_synapse_sign_muscle`); the neuron sign pass excludes muscle posts, so
    each NMJ carries exactly one predicted-sign note.

    The curated set covers the muscle classes with a textbook ionotropic complement and reproduces
    their textbook signs: body-wall (L-AChR/N-AChR ACh cation + unc-49 GABA anion -> cholinergic
    excitatory, GABAergic inhibitory, glutamatergic unpredicted); pharyngeal pm4/pm5 (eat-2 nicotinic
    + avr-15/glc-2 GluCl -> cholinergic excitatory, M3 glutamatergic inhibitory); enteric (exp-1/
    lgc-35 GABA-gated CATION -> GABA excitatory, the textbook exception). These assertions lock the
    deterministic build."""
    connectome, stats = built
    strip = lambda s: str(s).split("/")[-1]  # noqa: E731
    DS = "fenyves_derived_synapse_sign_muscle"

    # provenance-only dataset: present, hermaphrodite, owns NO connections
    ds = {strip(d.id): d for d in connectome.datasets}
    assert DS in ds
    assert str(ds[DS].sex) == "hermaphrodite"
    assert not [c for c in connectome.connections if strip(c.dataset) == DS]

    cell_kind = {strip(c.id): str(c.cell_type) for c in connectome.cells}

    def outcome(conn):
        for e in conn.evidence:
            if strip(e.dataset) == DS:
                return str(e.value)
        return None

    # sign set iff excitatory/inhibitory; complex/unpredicted leave it unset; every annotated post is
    # a muscle cell; dauer/male never annotated here
    annotated_ds = set()
    for c in connectome.connections:
        o = outcome(c)
        if o is None:
            continue
        assert str(c.connection_type) == "chemical"
        assert cell_kind.get(strip(c.post)) == "muscle"
        if o in ("excitatory", "inhibitory"):
            assert str(c.sign) == o
        else:
            assert o in ("complex", "unpredicted") and c.sign is None
        annotated_ds.add(strip(c.dataset))
    assert "cook_2019_male" not in annotated_ds  # male muscle has its own dataset (test below)
    assert "yim_2024_dauer" not in annotated_ds
    assert "cook_2019_hermaphrodite" in annotated_ds

    # deterministic tally over all hermaphrodite (non-dauer) muscle NMJs
    tally = Counter(outcome(c) for c in connectome.connections if outcome(c))
    assert dict(tally) == {
        "excitatory": 1819,
        "inhibitory": 347,
        "complex": 2,
        "unpredicted": 468,
    }
    assert stats.predicted_synapse_signs_muscle == dict(tally)

    # textbook spot-checks on cook_2019_hermaphrodite NMJs across the three muscle classes
    sign = {
        (strip(c.pre), strip(c.post)): o
        for c in connectome.connections
        if strip(c.dataset) == "cook_2019_hermaphrodite" and (o := outcome(c))
    }
    # body-wall: cholinergic motor -> excitatory, GABAergic -> inhibitory
    assert sign[("DA1", "BWM-DL06")] == "excitatory"
    assert sign[("DD1", "BWM-DL06")] == "inhibitory"
    # pharyngeal: M3 (glutamatergic) -> pm4/pm5 inhibitory (GluCl); cholinergic -> excitatory (eat-2)
    assert sign[("M3L", "pm4D")] == "inhibitory"
    assert sign[("M1", "pm4D")] == "excitatory"
    # enteric: DVB (GABAergic) -> intestinal muscle EXCITATORY (exp-1 GABA-gated cation)
    assert sign[("DVB", "intmuL")] == "excitatory"


def test_predicted_chemical_sign_muscle_male(built) -> None:
    """Part D (#116): the male muscle NMJ counterpart. The SAME engine and the SAME sex-neutral
    curated muscle substrate as the hermaphrodite muscle pass (body-wall/pharyngeal/enteric receptors
    are not known to be dimorphic), applied to the male connectome's NMJs with male presynaptic NT. A
    separate provenance-only dataset (`fenyves_derived_synapse_sign_muscle_male`); the male NEURON pass
    excludes muscle posts, so each male NMJ carries exactly one predicted-sign note.

    `complex` NMJs arise from co-transmission onto a cell with receptors of both polarities -- e.g.
    male neurons that gain GABA co-transmission (Wang 2024 male dimorphic) onto body-wall muscle
    (ACh-cation + unc-49 anion), or ACh+Glu co-transmitters onto pharyngeal pm4/pm5 (eat-2 cation +
    GluCl anion). These assertions lock the deterministic build."""
    connectome, stats = built
    strip = lambda s: str(s).split("/")[-1]  # noqa: E731
    DS = "fenyves_derived_synapse_sign_muscle_male"

    # provenance-only dataset: present, male, owns NO connections
    ds = {strip(d.id): d for d in connectome.datasets}
    assert DS in ds
    assert str(ds[DS].sex) == "male"
    assert not [c for c in connectome.connections if strip(c.dataset) == DS]

    cell_kind = {strip(c.id): str(c.cell_type) for c in connectome.cells}

    def outcome(conn):
        for e in conn.evidence:
            if strip(e.dataset) == DS:
                return str(e.value)
        return None

    # sign set iff excitatory/inhibitory; complex/unpredicted leave it unset; every annotated post is a
    # muscle cell; hermaphrodite/dauer datasets are never annotated here.
    annotated_ds = set()
    for c in connectome.connections:
        o = outcome(c)
        if o is None:
            continue
        assert str(c.connection_type) == "chemical"
        assert cell_kind.get(strip(c.post)) == "muscle"
        if o in ("excitatory", "inhibitory"):
            assert str(c.sign) == o
        else:
            assert o in ("complex", "unpredicted") and c.sign is None
        annotated_ds.add(strip(c.dataset))
    assert "cook_2019_hermaphrodite" not in annotated_ds
    assert "yim_2024_dauer" not in annotated_ds
    assert "cook_2019_male" in annotated_ds

    # deterministic tally over all male (non-dauer) muscle NMJs
    tally = Counter(outcome(c) for c in connectome.connections if outcome(c))
    assert dict(tally) == {
        "excitatory": 734,
        "inhibitory": 147,
        "complex": 16,
        "unpredicted": 186,
    }
    assert stats.predicted_synapse_signs_muscle_male == dict(tally)

    # textbook spot-checks (cook_2019_hermaphrodite NMJs onto body-wall muscle):
    sign = {
        (strip(c.pre), strip(c.post)): str(c.sign)
        for c in connectome.connections
        if strip(c.dataset) == "cook_2019_hermaphrodite" and str(c.connection_type) == "chemical"
    }
    # cholinergic motor neuron (DA/DB/VA/VB) -> body-wall muscle: excitatory (nAChR cation)
    assert sign[("DA1", "BWM-DL06")] == "excitatory"
    # GABAergic motor neuron (DD/VD) -> body-wall muscle: inhibitory (unc-49 anion)
    assert sign[("DD1", "BWM-DL06")] == "inhibitory"


def test_dauer_dataset(built) -> None:
    connectome, _ = built
    strip = lambda s: str(s).split("/")[-1]  # noqa: E731
    ds = {strip(d.id): d for d in connectome.datasets}
    dauer = ds["yim_2024_dauer"]
    assert str(dauer.sex) == "hermaphrodite"
    assert str(dauer.life_stage) == "dauer"
    conns = [c for c in connectome.connections if strip(c.dataset) == "yim_2024_dauer"]
    assert len(conns) == 2200
    # chemical only (the study did not reconstruct gap junctions); weight = synapse count
    assert all(str(c.connection_type) == "chemical" for c in conns)
    assert int(sum(c.weight for c in conns)) == 6371
    # the excretory duct cell (only non-neuron-graph partner) is a specific cell, not a placeholder
    exc = next(c for c in connectome.cells if c.name == "exc_duct")
    assert exc.unspecified is False and str(exc.anatomy) == "WBbt:0004540"


def test_dauer_contactome_ingested(built) -> None:
    """Yim 2024 dauer CONTACTOME (membrane adjacency), a new `adjacency` connection type. Undirected
    (both orientations stored, like gap junctions); weight = contact area, non-negative, no sign.
    From the SAME EM volume as the dauer synapses, so the substrate property holds: synapses are
    (almost entirely) a subset of contacts -- the key validation of a contactome layer."""
    connectome, _ = built
    strip = lambda s: str(s).split("/")[-1]  # noqa: E731

    ds = {strip(d.id): d for d in connectome.datasets}
    rec = ds["yim_2024_dauer_contactome"]
    assert str(rec.sex) == "hermaphrodite" and str(rec.life_stage) == "dauer"

    adj = [c for c in connectome.connections if strip(c.dataset) == "yim_2024_dauer_contactome"]
    assert len(adj) == 12160  # 6080 undirected contacts x both orientations
    assert all(str(c.connection_type) == "adjacency" for c in adj)
    assert all(c.weight > 0 and c.sign is None for c in adj)
    # symmetric: every a->b has a b->a
    directed = {(strip(c.pre), strip(c.post)) for c in adj}
    assert all((b, a) in directed for a, b in directed)

    # VALIDATION: dauer synapse pairs are a subset of contact pairs (same reconstruction).
    contact_pairs = {frozenset((strip(c.pre), strip(c.post))) for c in adj}
    contact_cells = {strip(c.pre) for c in adj} | {strip(c.post) for c in adj}
    syn_pairs = {
        frozenset((strip(c.pre), strip(c.post)))
        for c in connectome.connections
        if strip(c.dataset) == "yim_2024_dauer"
    }
    syn_pairs = {p for p in syn_pairs if len(p) == 2 and p <= contact_cells}
    overlap = len(syn_pairs & contact_pairs)
    assert overlap / len(syn_pairs) > 0.95  # ~99% of dauer synapses occur at a membrane contact


def test_brittin_contactome_ingested(built) -> None:
    """Brittin 2021 L4 (JSH) + adult (N2U) nerve-ring CONTACTOMES, as `adjacency` connections.
    Undirected (both orientations), weight = membrane-contact area (um^2), non-negative, no sign.
    Each is scored on the SAME EM series White 1986 scored synapses in, so the substrate property
    holds: White synapse pairs are (almost entirely) a subset of contact pairs -- the within-animal
    validation, done here against the matching white_1986 dataset for each stage."""
    connectome, _ = built
    strip = lambda s: str(s).split("/")[-1]  # noqa: E731

    ds = {strip(d.id): d for d in connectome.datasets}
    # (brittin contactome dataset, undirected contact count, matching White synapse dataset, stage)
    cases = [
        ("brittin_2021_l4_contactome", 4763, "white_1986_jsh", "L4"),
        ("brittin_2021_adult_contactome", 5245, "white_1986_n2u", "adult"),
    ]
    for cds, n_undirected, wds, stage in cases:
        assert str(ds[cds].sex) == "hermaphrodite" and str(ds[cds].life_stage) == stage

        adj = [c for c in connectome.connections if strip(c.dataset) == cds]
        assert len(adj) == n_undirected * 2  # undirected contacts x both orientations
        assert all(str(c.connection_type) == "adjacency" for c in adj)
        assert all(c.weight > 0 and c.sign is None for c in adj)
        directed = {(strip(c.pre), strip(c.post)) for c in adj}
        assert all((b, a) in directed for a, b in directed)  # symmetric

        # VALIDATION: White synapse pairs (same EM series) are a subset of contact pairs.
        contact_pairs = {frozenset((strip(c.pre), strip(c.post))) for c in adj}
        contact_cells = {strip(c.pre) for c in adj} | {strip(c.post) for c in adj}
        syn_pairs = {
            frozenset((strip(c.pre), strip(c.post)))
            for c in connectome.connections
            if strip(c.dataset) == wds
        }
        syn_pairs = {p for p in syn_pairs if len(p) == 2 and p <= contact_cells}
        overlap = len(syn_pairs & contact_pairs)
        assert overlap / len(syn_pairs) > 0.95  # ~99% L4, ~98% adult synapses occur at a contact


def test_contactome_surfaced_in_viz_kg_connections(built) -> None:
    """The contactome is surfaced in the cell-info panel's `kg_connections.json` as the symmetric
    `adj` relation (membrane contact). The contactome datasets appear in `datasets` *because* they are
    referenced by `adj` (no orphan codes), and `adj` is symmetric like gap junctions."""
    from celegans_connectome_kg.export.neuron_graph_json import kg_connections_map

    connectome, _ = built
    m = kg_connections_map(connectome)
    # the contactome datasets are present (now referenced by adj)
    assert any(d.endswith("_contactome") for d in m["datasets"])
    # only the known relation codes appear; adj is one of them and is actually used
    rels = {rel for cls in m["conn"].values() for rel in cls}
    assert rels <= {"o", "i", "e", "fo", "fi", "npo", "npi", "mao", "mai", "adj"}
    assert "adj" in rels
    # adj is symmetric: if A has B under adj, B has A under adj (same dataset codes)
    adj = {c: r["adj"] for c, r in m["conn"].items() if "adj" in r}
    a_cell = next(iter(adj))
    b_cell = next(iter(adj[a_cell]))
    assert a_cell in m["conn"].get(b_cell, {}).get("adj", {})
    # every dataset code is referenced by at least one conn entry (no orphans)
    used = {
        code
        for cls in m["conn"].values()
        for parts in cls.values()
        for partner in parts.values()
        for code in partner
    }
    assert used == {str(i) for i in range(len(m["datasets"]))}


def test_dataset_life_stage_backfill(built) -> None:
    """Every dataset carries a curated life stage; the Witvliet developmental series and the
    dauer dataset are distinguishable as structured data."""
    connectome, _ = built
    strip = lambda s: str(s).split("/")[-1]  # noqa: E731
    stage = {
        strip(d.id): (str(d.life_stage) if d.life_stage else None) for d in connectome.datasets
    }
    # every dataset is staged except the two that span stages: the non-dauer innexin expression
    # dataset and the predicted-sign derivation (applied across hermaphrodite stages)
    assert {k for k, v in stage.items() if v is None} == {
        "bhattacharya_2019_innexin",
        "fenyves_derived_synapse_sign",
        "fenyves_derived_synapse_sign_male",
        "fenyves_derived_synapse_sign_muscle",
        "fenyves_derived_synapse_sign_muscle_male",
    }
    assert stage["white_1986_jsh"] == "L4" and stage["white_1986_n2u"] == "adult"
    assert stage["witvliet_2020_1"] == "L1" and stage["witvliet_2020_5"] == "L2"
    assert stage["witvliet_2020_6"] == "L3" and stage["witvliet_2020_7"] == "adult"
    assert stage["cook_2019_male"] == "adult" and stage["yim_2024_dauer"] == "dauer"


def test_placeholder_endpoint_cells_flagged_and_sexless(built) -> None:
    """Class-level endpoint placeholders (the unspecified VA-class 'VAn', pharyngeal muscle
    classes, glands, etc.) are flagged ``unspecified`` and carry no sex-presence, so they can't
    masquerade as sex-specific cells in per-cell analyses."""
    connectome, _ = built
    placeholders = [c for c in connectome.cells if c.unspecified]
    names = {c.name for c in placeholders}
    assert {"VAn", "pm3", "g1"} <= names  # a VA-class neuron endpoint + pharyngeal muscle/gland
    assert all(list(c.sexes) == [] for c in placeholders)  # no sex-presence
    # VAn stays a grounded neuron with its one edge preserved — only the spurious sex tag is gone
    van = next(c for c in connectome.cells if c.name == "VAn")
    assert van.unspecified and str(van.cell_type) == "neuron"
    assert str(van.anatomy) == "WBbt:0005339"  # "VA neuron" (the class)


def test_hermaphrodite_specific_neurons_are_canonical(built) -> None:
    """The true hermaphrodite-specific neurons are HSN + VC1-6, plus PVPL/PVPR: the PVP pair is
    hermaphrodite-only because its male counterparts are the distinct male-specific neurons PVU/PVS
    (WBbt dimorphic relabel). The 'VAn' placeholder no longer leaks in (placeholders are sexless)."""
    connectome, _ = built
    herm_only = {
        c.name
        for c in connectome.cells
        if str(c.cell_type) == "neuron" and {str(s) for s in c.sexes} == {"hermaphrodite"}
    }
    assert herm_only == {
        "HSNL",
        "HSNR",
        "VC1",
        "VC2",
        "VC3",
        "VC4",
        "VC5",
        "VC6",
        "PVPL",
        "PVPR",
    }


def test_neurotransmitter_assignments_per_sex(built) -> None:
    """Wang 2024 (eLife 95402) male atlas: male-specific neurons get a call, and sexually-dimorphic
    sex-shared neurons carry distinct hermaphrodite vs male calls. Cell.neurotransmitter (the
    hermaphrodite/neuron-graph call) is left untouched."""
    connectome, stats = built
    strip = lambda s: str(s).split("/")[-1]  # noqa: E731
    na = connectome.neurotransmitter_assignments
    assert len(na) == stats.neurotransmitter_assignments == 119
    by = {(strip(a.cell), str(a.sex)): str(a.neurotransmitter) for a in na}
    # male-specific neurons now have a neurotransmitter (were None on the cell)
    assert by[("CEMDL", "male")] == "a"  # cholinergic
    assert by[("R7AL", "male")] == "d"  # dopaminergic ray neuron
    assert by[("R3BL", "male")] == "s"  # serotonergic ray neuron
    # sexually dimorphic sex-shared neuron: Glu in hermaphrodite, ACh in male (AIM switch)
    assert by[("AIML", "hermaphrodite")] == "ls" and by[("AIML", "male")] == "as"
    assert by[("ADFL", "hermaphrodite")] == "as" and by[("ADFL", "male")] == "ags"  # male +GABA
    # provenance + confidence recorded; Cell.neurotransmitter untouched for male-specific cells
    assert all("95402" in str(a.source) for a in na)
    cemdl = next(c for c in connectome.cells if c.name == "CEMDL")
    assert cemdl.neurotransmitter is None  # the per-sex call lives on the assignment, not the cell


def test_atlas_only_cells_minted_with_neurotransmitter(built) -> None:
    """Neurons in the Wang atlas but absent from the Cook connectome (CP0, DX4, EF4) are minted as
    grounded male neurons so their atlas neurotransmitter attaches; they carry no connections."""
    connectome, _ = built
    strip = lambda s: str(s).split("/")[-1]  # noqa: E731
    by_name = {c.name: c for c in connectome.cells}
    nt = {
        (strip(a.cell), str(a.sex)): str(a.neurotransmitter)
        for a in connectome.neurotransmitter_assignments
    }
    for name, wbbt, code in [
        ("CP0", "WBbt:0004903", "l"),
        ("DX4", "WBbt:0007845", "a"),
        ("EF4", "WBbt:0007841", "g"),
    ]:
        cell = by_name[name]
        assert str(cell.cell_type) == "neuron" and str(cell.anatomy) == wbbt
        assert {str(s) for s in cell.sexes} == {"male"}
        assert nt[(name, "male")] == code  # atlas call now attaches
    # DX4/EF4 are structurally connectivity-free (present in no connection). CP0 is no longer: as a
    # member of the CP-neuron grouping it now receives grouped NP expression and so predicted NP
    # edges in the derived male connectome -- but still no OBSERVED (Cook) structural connection.
    endpoints = {strip(c.pre) for c in connectome.connections} | {
        strip(c.post) for c in connectome.connections
    }
    assert {"DX4", "EF4"}.isdisjoint(endpoints)
    structural = {
        strip(c.pre) for c in connectome.connections if str(c.connection_type) != "neuropeptidergic"
    } | {
        strip(c.post)
        for c in connectome.connections
        if str(c.connection_type) != "neuropeptidergic"
    }
    assert "CP0" not in structural  # CP0's only edges are predicted (grouped) neuropeptide ones


def test_male_projection_uses_male_neurotransmitter(built) -> None:
    from celegans_connectome_kg.export.neuron_graph_json import male_cells_projection

    connectome, _ = built
    by_name = {c["name"]: c for c in male_cells_projection(connectome)}
    # male-specific neurons carry their Wang-atlas call; dimorphic AIM shows its male call (ACh)
    assert by_name["CEMDL"]["neurotransmitter"] == "a"
    assert by_name["R7AL"]["neurotransmitter"] == "d"
    assert by_name["AIML"]["neurotransmitter"] == "as"  # male call, not the herm "ls"
    # a sex-shared, non-dimorphic neuron falls back to its (shared) neurotransmitter
    assert by_name["AVAL"]["neurotransmitter"] == "a"


def test_datasets_tagged_by_sex(built) -> None:
    connectome, _ = built
    sex = {d.id.split("/")[-1]: str(d.sex) for d in connectome.datasets}
    assert sex["cook_2019_male"] == "male"
    assert sex["cook_2019_hermaphrodite"] == "hermaphrodite"
    assert sex["white_1986_whole"] == "hermaphrodite"  # neuron-graph = hermaphrodite


def test_cell_sex_presence(built) -> None:
    connectome, _ = built
    sexes = {c.name: {str(s) for s in c.sexes} for c in connectome.cells}
    assert sexes["AVAL"] == {"hermaphrodite", "male"}  # shared core neuron
    assert sexes["HSNL"] == {"hermaphrodite"}  # hermaphrodite-specific
    assert sexes["CEMDL"] == {"male"}  # male-specific sensory neuron
    assert sexes["R1AL"] == {"male"}  # male ray neuron


def test_cook_specific_cells_present_and_grounded(built) -> None:
    connectome, _ = built
    by_name = {c.name: c for c in connectome.cells}
    # male-specific cells were minted and grounded to WBbt
    for name in ("CEMDL", "R1AL", "CA9", "ailL", "dglL1"):
        assert name in by_name and by_name[name].anatomy
    # WBBT-ancestry cell typing
    assert str(by_name["CEMDL"].cell_type) == "neuron"
    assert str(by_name["ailL"].cell_type) == "muscle"  # anterior inner longitudinal muscle


def test_male_specific_cell_classes_from_wbbt(built) -> None:
    """Cook-only cells derive a class from their WBbt ``is_a`` parent (bare class token only).

    Bilateral male-specific cells group to their class; serially-repeated neurons and
    pharyngeal endpoints stay classless, matching neuron-graph.
    """
    connectome, _ = built
    cls = {c.name: (str(c.cell_class) if c.cell_class else None) for c in connectome.cells}
    # bilateral pairs group to their WBbt class term
    assert cls["R5AL"] == cls["R5AR"] == "R5A"
    assert cls["CEMDL"] == cls["CEMDR"] == cls["CEMVL"] == cls["CEMVR"] == "CEM"
    assert cls["PCAL"] == "PCA" and cls["MCML"] == "MCM"
    # serial neurons (parent "CA neuron"/"CP neuron") and pharyngeal endpoints keep no class
    assert cls["CA1"] is None and cls["CA9"] is None and cls["CP6"] is None
    assert cls["pm3"] is None and cls["g1"] is None


def test_gene_expression_ingest(built) -> None:
    connectome, stats = built
    strip = lambda s: str(s).split("/")[-1]  # noqa: E731
    genes = connectome.genes
    assert len(genes) == stats.genes
    assert all(g.id.startswith("WB:WBGene") for g in genes)
    assert len({g.id for g in genes}) == len(genes)  # genes deduped across sources by WBGene id
    assert {str(g.category) for g in genes} == {
        "metabotropic_receptor",
        "ionotropic_receptor",
        "innexin",
        "neuropeptide",
        "neuropeptide_receptor",
        "monoamine_receptor",
        "growth_factor_ligand",
        "growth_factor_receptor",
        "mechanoreceptor",
    }
    # Cook 2020 SI6 contribution is unchanged (309 records) by the added innexin datasets
    cook = [
        e for e in connectome.gene_expressions if strip(e.dataset) == "cook_2020_pharynx_expression"
    ]
    assert len(cook) == 309
    assert len(connectome.gene_expressions) == stats.gene_expressions
    assert any(d.id.endswith("cook_2020_pharynx_expression") for d in connectome.datasets)
    assert {str(e.confidence) for e in connectome.gene_expressions} <= {
        "reported",
        "putative",
        "grouped",  # Morillo serial-homolog grouping expansion (rays/IL2/CP/VC)
    }


def test_innexin_expression_dauer_split(built) -> None:
    """Bhattacharya 2019 Fig 1B innexin expression, split into non-dauer + dauer datasets so the
    dauer plasticity is explicit; class labels expand to member cells; genes reuse Cook's."""
    connectome, _ = built
    strip = lambda s: str(s).split("/")[-1]  # noqa: E731
    ge = connectome.gene_expressions
    nd = [e for e in ge if strip(e.dataset) == "bhattacharya_2019_innexin"]
    da = [e for e in ge if strip(e.dataset) == "bhattacharya_2019_innexin_dauer"]
    assert len(nd) == 2118 and len(da) == 1885
    ds = {strip(d.id): d for d in connectome.datasets}
    assert str(ds["bhattacharya_2019_innexin_dauer"].life_stage) == "dauer"
    assert ds["bhattacharya_2019_innexin"].life_stage is None  # non-dauer spans stages
    # the 6 innexins not already in Cook SI6 were added (keyed to WBGene)
    innex = {g.symbol for g in connectome.genes if str(g.category) == "innexin"}
    assert {"che-7", "inx-5", "inx-6", "inx-11", "inx-13", "eat-5"} <= innex
    # "both" -> record in both datasets (ADA/inx-1a); "non-dauer only" -> non-dauer only (HSN/inx-1)
    ada_nd = {
        (strip(e.cell), e.isoform)
        for e in nd
        if strip(e.cell) == "ADAL" and str(e.gene) == "WB:WBGene00002123"
    }
    ada_da = {
        (strip(e.cell), e.isoform)
        for e in da
        if strip(e.cell) == "ADAL" and str(e.gene) == "WB:WBGene00002123"
    }
    assert ("ADAL", "a") in ada_nd and ("ADAL", "a") in ada_da  # both
    assert any(str(e.cell).endswith("/HSNL") and str(e.gene) == "WB:WBGene00002123" for e in nd)
    assert not any(str(e.cell).endswith("/HSNL") and str(e.gene) == "WB:WBGene00002123" for e in da)


def test_gene_expression_per_cell_and_isoform(built) -> None:
    connectome, _ = built
    ge = connectome.gene_expressions

    def genes_of(cell):
        return {str(e.gene) for e in ge if str(e.cell).endswith("/" + cell)}

    # SI6's I1L/R class row expands to both member cells; gar-2 expressed, gar-1 not.
    for c in ("I1L", "I1R"):
        assert "WB:WBGene00001518" in genes_of(c)  # gar-2
        assert "WB:WBGene00001517" not in genes_of(c)  # gar-1 (blank in SI6)
    # inx-1 isoforms a and b are kept distinct (transcript qualifier), same persistent gene id.
    inx1 = [e for e in ge if str(e.cell).endswith("/I1L") and str(e.gene) == "WB:WBGene00002123"]
    assert {str(e.isoform) for e in inx1} == {"a", "b"}


def test_build_stats_partition(built) -> None:
    _, stats = built
    # cook_2019_male + morillo_2025_male (ligands) + morillo_2025_male_receptors
    # + morillo_2025_male_neuropeptide_lr (the derived male neuropeptide connectome)
    # + fenyves_derived_synapse_sign_male (the predicted male chemical-synapse sign, #110)
    # + fenyves_derived_synapse_sign_muscle_male (the male body-wall-muscle NMJ sign, #116)
    # + curated_male_monoamine (the curated male copulatory-circuit monoamine layer, Part D D4)
    assert stats.datasets_by_sex["male"] == 7
    assert stats.datasets_by_sex["hermaphrodite"] >= 15
    # most cells are shared; a substantial male-only and herm-only tail exist
    assert stats.cells_by_sex["hermaphrodite+male"] > 400
    assert stats.cells_by_sex.get("male", 0) > 100


def test_male_viz_projection(built) -> None:
    from celegans_connectome_kg.export.neuron_graph_json import (
        male_cells_projection,
        male_connections_projection,
        male_dataset,
    )

    connectome, _ = built
    cells = male_cells_projection(connectome)
    by_name = {c["name"]: c for c in cells}
    # shared + male-specific present; hermaphrodite-only excluded
    assert {"AVAL", "CEMDL", "R1AL"} <= set(by_name)
    assert "HSNL" not in by_name
    # type synthesis for male-specific cells (subtype absent -> neuron=i, muscle=b)
    assert by_name["CEMDL"]["type"] == "i" and by_name["ailL"]["type"] == "b"
    # shared cells keep their real NemaNode type + class
    assert by_name["AVAL"]["type"] == "i" and by_name["AVAL"]["class"] == "AVA"
    # male-specific bilateral pairs group by their WBbt class term (R5AL/R5AR -> R5A)
    assert by_name["R5AL"]["class"] == "R5A" and by_name["R5AR"]["class"] == "R5A"

    conns = male_connections_projection(connectome)
    assert conns and all("cook_2019_male" in c["synapses"] for c in conns)

    ds = male_dataset()
    assert ds["type"] == "male" and ds["datatypes"] == "cs,gj"


def test_pharynx_viz_projection(built) -> None:
    from celegans_connectome_kg.export.neuron_graph_json import (
        pharynx_cells_projection,
        pharynx_connections_projection,
        pharynx_dataset,
    )

    connectome, _ = built
    cells = pharynx_cells_projection(connectome)
    by_name = {c["name"]: c for c in cells}
    # pharyngeal cells present, with class grouping (M3L -> M3); non-pharyngeal excluded
    assert {"M3L", "M3R", "I1L", "MCL"} <= set(by_name)
    assert by_name["M3L"]["class"] == "M3" and by_name["M3R"]["class"] == "M3"
    assert "AVAL" not in by_name  # somatic neuron, not a pharynx-dataset endpoint

    conns = pharynx_connections_projection(connectome)
    assert conns and all("cook_2020_pharynx" in c["synapses"] for c in conns)

    ds = pharynx_dataset()
    assert ds["type"] == "pharynx" and ds["datatypes"] == "cs,gj"


def test_dauer_viz_projection(built) -> None:
    from celegans_connectome_kg.export.neuron_graph_json import (
        dauer_cells_projection,
        dauer_connections_projection,
        dauer_dataset,
    )

    connectome, _ = built
    cells = dauer_cells_projection(connectome)
    by_name = {c["name"]: c for c in cells}
    assert len(cells) == 221  # 181 neurons + muscle/other partners
    assert "exc_duct" in by_name  # the curated excretory-duct endpoint is projected

    conns = dauer_connections_projection(connectome)
    assert len(conns) == 2200
    # chemical only (no gap junctions reconstructed), weighted by synapse count
    assert all(c["type"] == "chemical" for c in conns)
    assert all("yim_2024_dauer" in c["synapses"] for c in conns)

    ds = dauer_dataset()
    # folded into the "head" life-stage series, positioned in the L3 region; chemical only
    assert ds["type"] == "head" and ds["datatypes"] == "cs"
    assert 25 <= ds["visualTime"] <= 34


def test_neuropeptide_viz_projection(built) -> None:
    from celegans_connectome_kg.export.neuron_graph_json import (
        neuropeptide_cells_projection,
        neuropeptide_connections_projection,
        neuropeptide_database_cells,
        neuropeptide_datasets,
    )

    connectome, _ = built

    # Each range model is its own viz database (collection np_sr/np_mr/np_lr), one "np" dataset each.
    datasets = neuropeptide_datasets()
    ids = [d["id"] for d in datasets]
    assert ids == ["ripoll_2023_np_sr", "ripoll_2023_np_mr", "ripoll_2023_np_lr"]
    assert all(len(d["id"]) <= 20 for d in datasets)  # datasets.id is varchar(20)
    assert all(len(d["name"]) <= 50 for d in datasets)  # datasets.name is varchar(50)
    assert [d["type"] for d in datasets] == ["np_sr", "np_mr", "np_lr"]  # own collections
    assert all(len(d["type"]) <= 20 for d in datasets)  # datasets.collection is varchar(20)
    assert all(d["datatypes"] == "np" for d in datasets)
    assert all("predicted" in d["description"].lower() for d in datasets)

    # All 302 hermaphrodite neurons of the network are projected as cells.
    cells = neuropeptide_cells_projection(connectome)
    assert len(cells) == 302

    # The database node set (upper-cased names + classes) covers those neurons.
    db_nodes = neuropeptide_database_cells(connectome)
    assert db_nodes == sorted(db_nodes) and len(db_nodes) == len(set(db_nodes))
    assert "AVAL" in db_nodes and "AVA" in db_nodes  # a cell and its class

    # Directed neuropeptidergic edges, keyed by the short viz dataset ids; union across ranges.
    conns = neuropeptide_connections_projection(connectome)
    assert len(conns) == 53558  # long-range is the superset (union of all edges)
    assert all(c["type"] == "neuropeptidergic" for c in conns)
    assert all(c["annotations"] == [] for c in conns)
    per_dataset = {i: 0 for i in ids}
    for c in conns:
        for dset in c["synapses"]:
            assert dset in per_dataset  # only short viz ids leak into the projection
            per_dataset[dset] += 1
    assert per_dataset == {
        "ripoll_2023_np_sr": 31417,
        "ripoll_2023_np_mr": 40425,
        "ripoll_2023_np_lr": 53558,
    }


def test_monoamine_connectome(built) -> None:
    """Ripoll-Sanchez 2023 predicted monoamine (aminergic) connectome: a single hermaphrodite/adult
    dataset with a new monoaminergic connection type; directed, weight = monoamine-receptor pathway
    count; 19 canonical aminergic source neurons."""
    connectome, _ = built
    strip = lambda s: str(s).split("/")[-1]  # noqa: E731
    # the published neuron↔neuron network (the derived end-organ monoamine layer is a separate
    # dataset, tested in test_endorgan_monoamine_targets)
    ma = [
        c
        for c in connectome.connections
        if str(c.connection_type) == "monoaminergic" and strip(c.dataset) == "ripoll_2023_monoamine"
    ]
    assert len(ma) == 2881
    assert {int(c.weight) for c in ma} == {1, 2, 3}
    ds = {strip(d.id): d for d in connectome.datasets}["ripoll_2023_monoamine"]
    assert str(ds.sex) == "hermaphrodite"
    # the 19 sources are the canonical aminergic neurons (dopamine/serotonin/tyramine/octopamine)
    sources = {strip(c.pre) for c in ma}
    assert len(sources) == 19
    assert {"ADEL", "NSML", "RIML", "RICL", "CEPDL", "PDEL"} <= sources


def test_monoamine_receptor_pairs_ingested(built) -> None:
    """The 14 monoamine-receptor pairs are ingested (Bentley et al. 2016), 4 monoamines."""
    connectome, _ = built
    pairs = connectome.monoamine_receptor_pairs
    assert len(pairs) == 14
    assert {p.monoamine for p in pairs} == {"Ser", "DA", "Oct", "Tyr"}
    assert all(p.receptor for p in pairs)
    # serotonin has receptors ser-1/4/5/7
    ser = {p.receptor for p in pairs if p.monoamine == "Ser"}
    assert ser == {"ser-1", "ser-4", "ser-5", "ser-7"}


def test_monoamine_viz_projection(built) -> None:
    from celegans_connectome_kg.export.neuron_graph_json import (
        monoamine_connections_projection,
        monoamine_database_cells,
        monoamine_datasets,
    )

    connectome, _ = built
    conns = monoamine_connections_projection(connectome)
    assert len(conns) == 2881
    assert all(c["type"] == "monoaminergic" for c in conns)
    assert all("ripoll_2023_ma" in c["synapses"] for c in conns)  # short viz id (varchar(20))
    ds = monoamine_datasets()
    assert len(ds) == 1
    assert ds[0]["type"] == "monoamine" and ds[0]["datatypes"] == "ma"
    assert len(ds[0]["id"]) <= 20 and len(ds[0]["name"]) <= 50
    db = monoamine_database_cells(connectome)
    assert "AVAL" in db or "ADEL" in db


def test_male_neuropeptide_viz_projection(built) -> None:
    """The derived male NP connectome projects as its own 'np_male' viz database (shared 'np'
    datatype), carrying male-specific neurons the hermaphrodite network cannot."""
    from celegans_connectome_kg.export.neuron_graph_json import (
        male_neuropeptide_cells_projection,
        male_neuropeptide_connections_projection,
        male_neuropeptide_database_cells,
        male_neuropeptide_datasets,
    )

    connectome, _ = built
    conns = male_neuropeptide_connections_projection(connectome)
    assert len(conns) == 20189
    assert all(c["type"] == "neuropeptidergic" for c in conns)
    assert all("morillo_np_male" in c["synapses"] for c in conns)  # short viz id (varchar(20))

    ds = male_neuropeptide_datasets()
    assert len(ds) == 1
    assert ds[0]["type"] == "np_male" and ds[0]["datatypes"] == "np"
    assert len(ds[0]["id"]) <= 20 and len(ds[0]["name"]) <= 50

    cells = male_neuropeptide_cells_projection(connectome)
    names = {c["name"] for c in cells}
    assert "CA7" in names  # a male-specific neuron participates
    # endpoints are a subset of male cells (no herm-specific leakage)
    herm_only = {c.name for c in connectome.cells if {str(s) for s in c.sexes} == {"hermaphrodite"}}
    assert not (names & herm_only)

    db = male_neuropeptide_database_cells(connectome)
    assert "CA7" in db  # validNodes upper-cased; male-specific present


def test_monoamine_receptor_expression_ingested(built) -> None:
    """The mechanistic layer resolves the 14 receptors to WBGene and ingests their per-neuron CeNGEN
    expression under its own dataset; every pair carries a resolved receptor_gene link."""
    connectome, _ = built
    strip = lambda s: str(s).split("/")[-1]  # noqa: E731

    ma_expr = [
        e
        for e in connectome.gene_expressions
        if strip(e.dataset) == "ripoll_2023_monoamine_expression"
    ]
    assert len(ma_expr) == 787
    assert all(str(e.confidence) == "reported" for e in ma_expr)

    # All 14 pairs link to a resolved receptor Gene node (WBGene), the stable expression join key.
    pairs = connectome.monoamine_receptor_pairs
    assert len(pairs) == 14
    gene_ids = {g.id for g in connectome.genes}
    assert all(p.receptor_gene and p.receptor_gene in gene_ids for p in pairs)

    ds = {strip(d.id): d for d in connectome.datasets}["ripoll_2023_monoamine_expression"]
    assert str(ds.sex) == "hermaphrodite" and str(ds.life_stage) == "adult"


def test_monoamine_ionotropic_receptors_ingested(built) -> None:
    """The eight ionotropic (ligand-gated) monoamine receptors -- the amine-gated Cys-loop channels
    mod-1/lgc-40/50/52/53/54/55/56 -- enter the KG as expression-only genes: category
    ionotropic_receptor, per-neuron CeNGEN threshold-4 expression under their own dataset, and --
    unlike the GPCR receptors -- no monoaminergic edges/pairs. lgc-51 (accessory subunit, not itself
    amine-gated) is excluded."""
    from collections import Counter

    connectome, _ = built
    strip = lambda s: str(s).split("/")[-1]  # noqa: E731

    # symbol -> expected (WBGene id, expressing-neuron count)
    expected = {
        "mod-1": ("WB:WBGene00003386", 28),
        "lgc-40": ("WB:WBGene00020767", 29),
        "lgc-53": ("WB:WBGene00020657", 68),
        "lgc-55": ("WB:WBGene00013746", 41),
        "lgc-50": ("WB:WBGene00020605", 60),
        "lgc-52": ("WB:WBGene00013517", 14),
        "lgc-54": ("WB:WBGene00020528", 17),
        "lgc-56": ("WB:WBGene00001588", 41),
    }
    genes = {g.symbol: g for g in connectome.genes}
    assert set(expected) <= set(genes)
    assert all(genes[s].id == wb for s, (wb, _) in expected.items())
    assert all(str(genes[s].category) == "ionotropic_receptor" for s in expected)
    assert "lgc-51" not in genes  # accessory subunit, deliberately excluded

    mi_expr = [
        e
        for e in connectome.gene_expressions
        if strip(e.dataset) == "cengen_2021_monoamine_ionotropic_expression"
    ]
    assert len(mi_expr) == sum(n for _, n in expected.values()) == 298
    by_gene = Counter(strip(e.gene) for e in mi_expr)
    assert all(by_gene[wb] == n for _, (wb, n) in expected.items())
    assert all(str(e.confidence) == "reported" for e in mi_expr)

    ds = {strip(d.id): d for d in connectome.datasets}[
        "cengen_2021_monoamine_ionotropic_expression"
    ]
    assert str(ds.sex) == "hermaphrodite" and str(ds.life_stage) == "adult"

    # Ionotropic receptors are not GPCRs: they must not appear in the monoamine (GPCR) pairs.
    assert not any(p.receptor in expected for p in connectome.monoamine_receptor_pairs)


def test_monoamine_pairs_map_matches_weight(built) -> None:
    """The reconstructed per-edge attribution reproduces the published monoamine weights exactly
    (0 mismatches), and the class-level viz map surfaces the mediating receptors by symbol."""
    import csv
    from collections import defaultdict

    from celegans_connectome_kg.export.neuron_graph_json import monoamine_pairs_map

    connectome, _ = built
    edge_pairs = REPO / "data" / "ripoll-2023-monoamine" / "mechanistic" / "edge_pairs.csv"

    # Cell-level check: for every edge, #mediating pairs == monoaminergic weight (0 mismatches).
    per_edge = defaultdict(int)
    with open(edge_pairs, newline="") as f:
        for r in csv.DictReader(f):
            per_edge[(r["source"], r["target"])] += 1
    assert sum(per_edge.values()) == 4127  # = sum of all 2,881 edge weights

    published = {}
    for c in connectome.connections:
        if str(c.connection_type) != "monoaminergic":
            continue
        if str(c.dataset).rsplit("/", 1)[-1] != "ripoll_2023_monoamine":
            continue  # the derived end-organ monoamine layer is a separate dataset
        pre = str(c.pre).rsplit("/", 1)[-1]
        post = str(c.post).rsplit("/", 1)[-1]
        published[(pre, post)] = int(c.weight)
    assert dict(per_edge) == published  # exact decomposition of the published weights
    assert len(published) == 2881

    # Class-level viz map: 14 pairs, and NSM->AIZ is mediated by all three serotonin receptors.
    m = monoamine_pairs_map(connectome, edge_pairs)
    assert len(m["pairs"]) == 14
    nsm_aiz = m["conn"]["NSM"]["AIZ"]
    recs = {m["pairs"][i][1] for i in nsm_aiz}
    assert recs == {"ser-1", "ser-4", "ser-5"}
    assert all(m["pairs"][i][0] == "Ser" for i in nsm_aiz)


def test_neuropeptide_receptor_pairs_ingested(built) -> None:
    """The 92 deorphanized NPP-GPCR pairs are ingested as KG entities, with EC50 + GPCR class."""
    connectome, _ = built
    pairs = connectome.neuropeptide_receptor_pairs
    assert len(pairs) == 92
    assert all(p.ligand and p.gpcr for p in pairs)
    assert all(p.ec50_nm is not None for p in pairs)  # all 92 matched an EC50 in Table S5
    # The first pair (canonical order) is nlp-40 -> aex-2.
    first = min(pairs, key=lambda p: int(str(p.id).rsplit("/", 1)[-1]))
    assert (first.ligand, first.gpcr) == ("nlp-40", "aex-2")


def test_neuropeptide_expression_ingested(built) -> None:
    """Per-neuron NPP/GPCR expression is ingested as GeneExpression under its own dataset, with the
    genes categorized and the 12 genes shared with existing datasets not duplicated."""
    connectome, _ = built
    strip = lambda s: str(s).split("/")[-1]  # noqa: E731

    np_expr = [
        e for e in connectome.gene_expressions if strip(e.dataset) == "ripoll_2023_expression"
    ]
    assert len(np_expr) == 3514
    assert all(str(e.confidence) == "reported" for e in np_expr)

    # 49 NPP + 51 GPCR genes, categorized; genes keyed by WBGene (shared, not duplicated).
    npp = [g for g in connectome.genes if str(g.category) == "neuropeptide"]
    npr = [g for g in connectome.genes if str(g.category) == "neuropeptide_receptor"]
    assert len(npr) == 51 and len(npp) >= 49
    assert len({g.id for g in connectome.genes}) == len(connectome.genes)  # no dup gene ids

    # The expression dataset is a hermaphrodite / adult CeNGEN source.
    ds = {strip(d.id): d for d in connectome.datasets}["ripoll_2023_expression"]
    assert str(ds.sex) == "hermaphrodite" and str(ds.life_stage) == "adult"


def test_neuropeptide_network_derivable_from_expression(built) -> None:
    """The KG can DERIVE the neuropeptide network from first principles: joining per-neuron
    expression with the NPP-GPCR pairs (source expresses ligand, target expresses cognate GPCR)
    reproduces the published long-range connectome exactly."""
    from collections import defaultdict

    connectome, _ = built
    strip = lambda s: str(s).split("/")[-1]  # noqa: E731

    # expression keyed by WBGene (the stable join key — some ligand/gpcr symbols are synonyms of a
    # different canonical gene symbol, e.g. nlp-54 == trh-1, so a symbol join would be wrong).
    expr = defaultdict(set)
    for e in connectome.gene_expressions:
        if strip(e.dataset) == "ripoll_2023_expression":
            expr[e.gene].add(strip(e.cell))

    # derive edges by joining pairs to expression through the pairs' WBGene gene links
    derived = defaultdict(int)
    for p in connectome.neuropeptide_receptor_pairs:
        for s in expr.get(p.ligand_gene, ()):
            for t in expr.get(p.gpcr_gene, ()):
                derived[(s, t)] += 1

    # published long-range network from the KG connections
    published = {}
    for c in connectome.connections:
        if strip(c.dataset) == "ripoll_2023_neuropeptide_lr":
            published[(strip(c.pre), strip(c.post))] = int(c.weight)

    assert dict(derived) == published  # exact first-principles reconstruction, 53,558 edges
    assert len(published) == 53558


def test_morillo_male_expression_ingested(built) -> None:
    """Morillo et al. 2025 (PMID 40682776) male snRNA-seq atlas, Phase A: sex-shared FLP/NLP/INS
    neuropeptide-ligand expression as two sex-tagged GeneExpression datasets (male + herm),
    binarized at a CeNGEN-calibrated cutoff. Class columns expand to member cells; merged clusters
    and non-neuronal columns are dropped; male-specific neurons are included."""
    connectome, _ = built
    strip = lambda s: str(s).split("/")[-1]  # noqa: E731

    # Two sex-tagged adult datasets.
    ds = {strip(d.id): d for d in connectome.datasets}
    assert str(ds["morillo_2025_male"].sex) == "male"
    assert str(ds["morillo_2025_hermaphrodite"].sex) == "hermaphrodite"
    assert all(
        str(ds[k].life_stage) == "adult"
        for k in ("morillo_2025_male", "morillo_2025_hermaphrodite")
    )

    herm = [
        e for e in connectome.gene_expressions if strip(e.dataset) == "morillo_2025_hermaphrodite"
    ]
    male = [e for e in connectome.gene_expressions if strip(e.dataset) == "morillo_2025_male"]
    assert len(herm) == 1556 and len(male) == 1199
    # herm ligand sheet has no serial-homolog groupings (rays/CP are male-only) -> all per-cell.
    assert all(str(e.confidence) == "reported" for e in herm)
    # male sheet mixes per-cell/class (reported) with serial-homolog groupings (grouped).
    male_conf = {str(e.confidence) for e in male}
    assert male_conf == {"reported", "grouped"}
    # grouped calls land on ray / CP / IL2 members (expanded from RnA/RnB/CP Neurons/IL2* columns)
    grouped_cells = {strip(e.cell) for e in male if str(e.confidence) == "grouped"}
    assert {"R1AL", "R9BR", "CP0", "CP9", "IL2DL"} <= grouped_cells
    # PVS is an individual male-specific neuron (WBbt:0007837), a per-cell 'reported' call
    pvs = [e for e in male if strip(e.cell) == "PVS"]
    assert pvs and all(str(e.confidence) == "reported" for e in pvs)

    # 133 curated neuropeptide-ligand genes, keyed by WBGene so they share with the Ripoll
    # neuropeptide gene nodes (no duplication). nlp-73/nlp-77 resolve to their canonical
    # WormBase synonyms ctdh-1 (WBGene00013964) / srlf-1 (WBGene00015514).
    mo_genes = {strip(e.gene) for e in herm + male}
    assert len(mo_genes) <= 133
    # nlp-73 (ctdh-1), nlp-77 (srlf-1)
    assert {"WB:WBGene00013964", "WB:WBGene00015514"} <= mo_genes
    assert len({g.id for g in connectome.genes}) == len(connectome.genes)

    herm_cells = {strip(e.cell) for e in herm}
    male_cells = {strip(e.cell) for e in male}
    # class columns fan out to member cells (herm "ADE" -> ADEL + ADER)
    assert {"ADEL", "ADER"} <= herm_cells
    # male-specific neurons are included (CEM class + individually-named male neurons)
    assert {"CEMDL", "CEMDR", "CEMVL", "CEMVR", "HOA", "HOB"} <= male_cells
    male_only = {c.name for c in connectome.cells if {str(s) for s in c.sexes} == {"male"}}
    assert male_cells & male_only  # genuine male-specific coverage
    # merged clusters ("PHA/PHB/ASH", "PHA/PHB") are dropped, not fanned out
    assert "PHAL" not in herm_cells and "PHAL" not in male_cells


def test_pvp_male_dimorphic_identity(built) -> None:
    """The PVP pair is sexually dimorphic in name AND ontology (WBbt audit): the hermaphrodite
    neurons PVPL/PVPR (WBbt:0004082 / WBbt:0004078) are, in the male, the distinct male-specific
    neurons PVU/PVS (WBbt:0007836 / WBbt:0007837). CIRCE had folded the male EM under the herm
    names; the build relabels male PVPL->PVU, PVPR->PVS so each cell carries the correct identity."""
    connectome, _ = built
    strip = lambda s: str(s).split("/")[-1]  # noqa: E731
    C = {c.name: c for c in connectome.cells}

    # PVU/PVS exist as male-only cells with their male-specific WBbt terms.
    assert str(C["PVU"].anatomy) == "WBbt:0007836" and {str(s) for s in C["PVU"].sexes} == {"male"}
    assert str(C["PVS"].anatomy) == "WBbt:0007837" and {str(s) for s in C["PVS"].sexes} == {"male"}
    # PVPL/PVPR are now hermaphrodite-only (their male occurrence moved to PVU/PVS).
    assert {str(s) for s in C["PVPL"].sexes} == {"hermaphrodite"}
    assert {str(s) for s in C["PVPR"].sexes} == {"hermaphrodite"}

    # The male Cook EM edges moved: PVU/PVS carry male edges, PVPL/PVPR carry none.
    male_ds = {strip(d.id) for d in connectome.datasets if str(d.sex) == "male"}
    male_eps = {strip(c.pre) for c in connectome.connections if strip(c.dataset) in male_ds} | {
        strip(c.post) for c in connectome.connections if strip(c.dataset) in male_ds
    }
    assert {"PVU", "PVS"} <= male_eps
    assert "PVPL" not in male_eps and "PVPR" not in male_eps


def test_morillo_receptor_expression_ingested(built) -> None:
    """Morillo 2025 Phase B: neuropeptide-receptor (NPP-GPCR) expression from the genome-wide atlas
    (mmc12, cluster-level), both sexes, binarized at a receptor-specific CeNGEN-calibrated cutoff.
    The receptor side the male neuropeptide connectome needs (ligands came from mmc8 in Phase A)."""
    connectome, _ = built
    strip = lambda s: str(s).split("/")[-1]  # noqa: E731

    ds = {strip(d.id): d for d in connectome.datasets}
    assert str(ds["morillo_2025_male_receptors"].sex) == "male"
    assert str(ds["morillo_2025_hermaphrodite_receptors"].sex) == "hermaphrodite"
    assert all(
        str(ds[k].life_stage) == "adult"
        for k in ("morillo_2025_male_receptors", "morillo_2025_hermaphrodite_receptors")
    )

    herm = [
        e
        for e in connectome.gene_expressions
        if strip(e.dataset) == "morillo_2025_hermaphrodite_receptors"
    ]
    male = [
        e for e in connectome.gene_expressions if strip(e.dataset) == "morillo_2025_male_receptors"
    ]
    assert len(herm) == 1720 and len(male) == 2094
    # receptors include serial-homolog groupings (rays/CP/IL2) -> a mix of reported + grouped.
    assert {str(e.confidence) for e in male} == {"reported", "grouped"}
    assert {str(e.confidence) for e in herm} <= {"reported", "grouped"}

    # 45 NPP-GPCR receptors, category neuropeptide_receptor, keyed by WBGene so they share with the
    # Ripoll receptor gene nodes (no duplication). 6 (npr-37/39/40/41/42/43) are below mmc12's 0.5%
    # inclusion threshold and absent.
    recv = [g for g in connectome.genes if str(g.category) == "neuropeptide_receptor"]
    assert len({g.id for g in recv}) == len(recv)  # receptor gene nodes deduped by WBGene
    assert len({strip(e.gene) for e in herm + male}) == 45

    herm_cells = {strip(e.cell) for e in herm}
    male_cells = {strip(e.cell) for e in male}
    # cross-sex columns (mmc12 lists all clusters in every sheet) are resolved per sex, not errored:
    # hermaphrodite-specific VCn/HSN only in herm; male-specific CEM only in male.
    male_only = {c.name for c in connectome.cells if {str(s) for s in c.sexes} == {"male"}}
    assert male_cells & male_only  # male-specific receptor coverage
    assert not (herm_cells & male_only)  # no male-specific cells leak into the herm dataset
    assert "HSNL" not in male_cells  # herm-specific neuron absent from the male dataset


def test_morillo_male_neuropeptide_connectome_derived(built) -> None:
    """Phase C: the DERIVED male long-range neuropeptide connectome. Built in-build from the Morillo
    male ligand + receptor layers via the 92 Beets pairs, by the same engine that reproduces Ripoll's
    published 53,558-edge herm network exactly -- so it is the validated long-range method applied to
    male expression, the first male neuropeptidergic connectome. Edges carry male-specific neurons
    (which the hermaphrodite Ripoll network cannot), and the dataset is tagged male."""
    connectome, _ = built
    strip = lambda s: str(s).split("/")[-1]  # noqa: E731

    ds = {strip(d.id): d for d in connectome.datasets}
    rec = ds["morillo_2025_male_neuropeptide_lr"]
    assert str(rec.sex) == "male" and str(rec.life_stage) == "adult"

    edges = [
        c for c in connectome.connections if strip(c.dataset) == "morillo_2025_male_neuropeptide_lr"
    ]
    assert len(edges) == 20189
    assert all(str(c.connection_type) == "neuropeptidergic" for c in edges)
    # weight = number of mediating NPP-GPCR pairs; integer-valued, >=1
    assert min(c.weight for c in edges) == 1.0 and max(c.weight for c in edges) == 11.0
    assert all(c.weight == int(c.weight) for c in edges)

    # Male-specific neurons participate -- the whole point of a male connectome (CA7 is male-specific).
    male_only = {c.name for c in connectome.cells if {str(s) for s in c.sexes} == {"male"}}
    endpoints = {strip(c.pre) for c in edges} | {strip(c.post) for c in edges}
    assert endpoints & male_only
    assert "CA7" in endpoints
    # Serial-homolog grouping expansion now puts ray and CP neurons in the male connectome;
    # PVS (ex-"male PVPR", a ligand source) participates while PVU (no Morillo expression) does not.
    assert "R1AL" in endpoints and "CP0" in endpoints
    assert "PVS" in endpoints and "PVU" not in endpoints
    # Herm-specific neurons must NOT appear (the male expression layer excludes them).
    herm_only = {c.name for c in connectome.cells if {str(s) for s in c.sexes} == {"hermaphrodite"}}
    assert not (endpoints & herm_only)

    # Every endpoint is a real cell in the graph (no stray minted names), and present in the male sex.
    male_cells = {c.name for c in connectome.cells if "male" in {str(s) for s in c.sexes}}
    assert endpoints <= male_cells


def test_neuropeptide_pairs_map_cell_level_matches_weight(built) -> None:
    """Per-edge pair attribution reproduces the published edge weights exactly (validation), and
    the class-level viz map surfaces the mediating pairs by gene symbol."""
    from celegans_connectome_kg.export.neuron_graph_json import neuropeptide_pairs_map

    connectome, _ = built
    edge_pairs = REPO / "data" / "ripoll-2023-neuropeptide" / "mechanistic" / "edge_pairs.csv"

    # Cell-level check: for every edge, #mediating pairs == long-range weight (0 mismatches).
    import csv
    from collections import defaultdict

    per_edge = defaultdict(int)
    with open(edge_pairs, newline="") as f:
        for r in csv.DictReader(f):
            per_edge[(r["source"], r["target"])] += 1
    assert sum(per_edge.values()) == 145834

    lr = {}
    for c in connectome.connections:
        if str(c.connection_type) != "neuropeptidergic":
            continue
        if str(c.dataset).rsplit("/", 1)[-1] != "ripoll_2023_neuropeptide_lr":
            continue
        pre = str(c.pre).rsplit("/", 1)[-1]
        post = str(c.post).rsplit("/", 1)[-1]
        lr[(pre, post)] = int(c.weight)
    assert per_edge == lr  # exact decomposition of the published long-range weights

    # Class-level viz map: 92 pairs, and AVA->ADA is mediated by flp-18 -> npr-4.
    m = neuropeptide_pairs_map(connectome, edge_pairs)
    assert len(m["pairs"]) == 92
    ava_ada = m["conn"]["AVA"]["ADA"]
    sym = {(m["pairs"][i][0], m["pairs"][i][1]) for i in ava_ada}
    assert ("flp-18", "npr-4") in sym


def test_derive_neuropeptide_edges_reproduces_published_herm_network() -> None:
    """The derivation engine the male connectome uses (derive_neuropeptide_edges), fed CIRCE's OWN
    Ripoll expression + the 92 pairs, reproduces the published 53,558-edge hermaphrodite long-range
    network EXACTLY (identical edge set and per-edge weights). This is what makes the male connectome
    a validated method on male data rather than a bespoke one -- so it is pinned as a unit test."""
    import csv
    from collections import defaultdict

    from celegans_connectome_kg.ingest.neuropeptide import (
        derive_neuropeptide_edges,
        read_neuropeptide_genes,
        read_neuropeptide_pairs,
    )

    mech = REPO / "data" / "ripoll-2023-neuropeptide" / "mechanistic"
    genes = read_neuropeptide_genes(mech / "np_genes.csv")  # symbol -> gene (with WBGene)
    # Ripoll's own recovered per-neuron expression, keyed by the same WBGene the pairs resolve to.
    lig: dict[str, set[str]] = defaultdict(set)
    rec: dict[str, set[str]] = defaultdict(set)
    with open(mech / "np_gene_expression.csv", newline="") as f:
        for r in csv.DictReader(f):
            g = genes[r["gene_symbol"].strip()]
            wb = g.wbgene.split(":")[-1]
            cell = r["cell"].strip()
            (lig if str(g.category) == "neuropeptide" else rec)[wb].add(cell)
    pairs = [
        (genes[p.ligand].wbgene.split(":")[-1], genes[p.gpcr].wbgene.split(":")[-1])
        for p in read_neuropeptide_pairs(mech / "npp_gpcr_pairs.csv")
    ]
    derived = derive_neuropeptide_edges(lig, rec, pairs)

    truth: dict[tuple[str, str], int] = defaultdict(int)
    with open(mech / "edge_pairs.csv", newline="") as f:
        for r in csv.DictReader(f):
            truth[(r["source"], r["target"])] += 1

    assert len(derived) == 53558
    assert dict(derived) == dict(truth)  # identical edges AND per-edge weights, 0 mismatches
