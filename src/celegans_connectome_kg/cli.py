"""Command-line entry point for the pipeline.

Stages are stubs in Phase 0; each is filled in over the roadmap (see docs/PLANNING.md).
"""

from collections import Counter
from pathlib import Path

import click

DEFAULT_NEURON_GRAPH_DIR = Path("data/neuron-graph")
DEFAULT_WBBT_JSON = Path("data/wbbt/wbbt.json")
DEFAULT_CURATION = Path("data/curation/anatomy_curation.csv")
DEFAULT_ENDPOINT_CELLS = Path("data/curation/connection_endpoint_cells.csv")
DEFAULT_CLASS_CURATION = Path("data/curation/class_anatomy_curation.csv")
DEFAULT_NT_CURATION = Path("data/curation/neurotransmitter_curation.csv")
DEFAULT_OUTPUT_DIR = Path("outputs")
DEFAULT_COOK_XLSX = Path(
    "data/cook-2019-connectome/SI5_connectome_adjacency_matrices_corrected_2020.xlsx"
)
DEFAULT_COOK_ALIASES = Path("data/curation/cook_name_aliases.csv")
DEFAULT_COOK_ANATOMY = Path("data/curation/cook_anatomy_curation.csv")
DEFAULT_COOK_2020_EDGES = Path("data/cook-2020-pharynx/edges.csv")
DEFAULT_BHATLA_I2 = Path("data/bhatla-2015-i2/i2_synapses.csv")
DEFAULT_DAUER = Path("data/yim-2024-dauer/dauer_connections.csv")
DEFAULT_LIFE_STAGE = Path("data/curation/dataset_life_stage.csv")
DEFAULT_NEUROTRANSMITTER = Path("data/wang-neurotransmitter-atlas/sex_neurotransmitters.csv")
DEFAULT_ATLAS_ONLY_CELLS = Path("data/curation/atlas_only_cells.csv")
DEFAULT_INNEXIN_EXPR = Path("data/bhattacharya-2019-innexin/innexin_expression.csv")
DEFAULT_INNEXIN_GENES = Path("data/bhattacharya-2019-innexin/innexin_genes.csv")
DEFAULT_NEUROPEPTIDE_DIR = Path("data/ripoll-2023-neuropeptide")
DEFAULT_NEUROPEPTIDE_PAIRS = Path("data/ripoll-2023-neuropeptide/mechanistic/npp_gpcr_pairs.csv")
DEFAULT_NEUROPEPTIDE_GENES = Path("data/ripoll-2023-neuropeptide/mechanistic/np_genes.csv")
DEFAULT_NEUROPEPTIDE_EXPR = Path("data/ripoll-2023-neuropeptide/mechanistic/np_gene_expression.csv")
DEFAULT_GHADDAR_ATLAS = Path("data/ghaddar-2023-whole-body/npp_gpcr_celltype_expression.csv")
DEFAULT_GF_GENES = Path("data/curated-growth-factor-tgfb/genes.csv")
DEFAULT_GF_PAIRS = Path("data/curated-growth-factor-tgfb/ligand_receptor_pairs.csv")
DEFAULT_GF_EDGES = Path("data/curated-growth-factor-tgfb/edges.csv")
DEFAULT_MALE_MONOAMINE_EDGES = Path("data/curated-male-monoamine/edges.csv")
DEFAULT_MONOAMINE_DIR = Path("data/ripoll-2023-monoamine")
DEFAULT_MONOAMINE_NETWORK = Path("data/ripoll-2023-monoamine/monoamine_network.csv")
DEFAULT_MONOAMINE_PAIRS = Path("data/ripoll-2023-monoamine/monoamine_pairs.csv")
DEFAULT_MONOAMINE_GENES = Path(
    "data/ripoll-2023-monoamine/mechanistic/monoamine_receptor_genes.csv"
)
DEFAULT_MONOAMINE_EXPR = Path(
    "data/ripoll-2023-monoamine/mechanistic/monoamine_receptor_expression.csv"
)
DEFAULT_MONOAMINE_EDGE_PAIRS = Path("data/ripoll-2023-monoamine/mechanistic/edge_pairs.csv")
DEFAULT_MONOAMINE_IONOTROPIC_GENES = Path(
    "data/cengen-monoamine-ionotropic/monoamine_ionotropic_genes.csv"
)
DEFAULT_MONOAMINE_IONOTROPIC_EXPR = Path(
    "data/cengen-monoamine-ionotropic/monoamine_ionotropic_expression.csv"
)
DEFAULT_IONOTROPIC_RECEPTOR_GENES = Path(
    "data/cengen-ionotropic-receptors/ionotropic_receptor_genes.csv"
)
DEFAULT_IONOTROPIC_RECEPTOR_EXPR = Path(
    "data/cengen-ionotropic-receptors/ionotropic_receptor_expression.csv"
)
DEFAULT_MORILLO_MALE_IONOTROPIC_EXPR = Path(
    "data/morillo-2025-male/morillo_male_ionotropic_receptor_expression.csv"
)
DEFAULT_MUSCLE_IONOTROPIC_EXPR = Path(
    "data/muscle-ionotropic-receptors/muscle_ionotropic_receptor_expression.csv"
)
DEFAULT_GENE_EXPR_XLSX = Path("data/cook-2020-pharynx/SI6_gene_expression.xlsx")
DEFAULT_GENE_MAP = Path("data/cook-2020-pharynx/si6_genes.csv")
DEFAULT_COOK_WORMATLAS = Path("data/curation/cook_wormatlas_class.csv")
DEFAULT_MORILLO_GENES = Path("data/morillo-2025-male/morillo_genes.csv")
DEFAULT_MORILLO_HERM_EXPR = Path("data/morillo-2025-male/morillo_herm_expression.csv")
DEFAULT_MORILLO_MALE_EXPR = Path("data/morillo-2025-male/morillo_male_expression.csv")
DEFAULT_MORILLO_RECEPTOR_GENES = Path("data/morillo-2025-male/morillo_receptor_genes.csv")
DEFAULT_MORILLO_HERM_RECEPTOR_EXPR = Path(
    "data/morillo-2025-male/morillo_herm_receptor_expression.csv"
)
DEFAULT_MORILLO_MALE_RECEPTOR_EXPR = Path(
    "data/morillo-2025-male/morillo_male_receptor_expression.csv"
)
DEFAULT_MORILLO_GROUPINGS = Path("data/morillo-2025-male/morillo_groupings.csv")
DEFAULT_YIM_CONTACTOME = Path("data/yim-2024-dauer/dauer_contactome.csv")
DEFAULT_BRITTIN_L4_CONTACTOME = Path("data/brittin-2021-contactome/l4_contactome.csv")
DEFAULT_BRITTIN_ADULT_CONTACTOME = Path("data/brittin-2021-contactome/adult_contactome.csv")


@click.group()
@click.version_option()
def main() -> None:
    """cckg — C. elegans connectome knowledge graph pipeline."""


@main.command()
@click.option(
    "--data-dir",
    type=click.Path(exists=True, file_okay=False, path_type=Path),
    default=DEFAULT_NEURON_GRAPH_DIR,
    show_default=True,
    help="Pinned neuron-graph snapshot directory.",
)
def ingest(data_dir: Path) -> None:
    """Read pinned neuron-graph files into normalized records. [Phase 2]"""
    from celegans_connectome_kg.ingest.neuron_graph import load_neuron_graph

    data = load_neuron_graph(data_dir)
    by_type = Counter(c.connection_type for c in data.connections)
    by_dataset = Counter(c.dataset_id for c in data.connections)
    click.echo(f"cells:       {len(data.cells)}")
    click.echo(f"datasets:    {len(data.datasets)}")
    click.echo(f"connections: {len(data.connections)}")
    for t in ("chemical", "gap_junction", "functional"):
        click.echo(f"  {t:13} {by_type.get(t, 0)}")
    click.echo(f"datasets with connections: {len(by_dataset)}")


@main.command()
@click.option(
    "--data-dir",
    type=click.Path(exists=True, file_okay=False, path_type=Path),
    default=DEFAULT_NEURON_GRAPH_DIR,
    show_default=True,
    help="Pinned neuron-graph snapshot directory.",
)
@click.option(
    "--wbbt",
    type=click.Path(exists=True, dir_okay=False, path_type=Path),
    default=DEFAULT_WBBT_JSON,
    show_default=True,
    help="Pinned WBBT OBO-graph JSON.",
)
@click.option(
    "--out-dir",
    type=click.Path(file_okay=False, path_type=Path),
    default=DEFAULT_OUTPUT_DIR,
    show_default=True,
    help="Where to write the match report and work-list.",
)
@click.option(
    "--curation",
    type=click.Path(dir_okay=False, path_type=Path),
    default=DEFAULT_CURATION,
    show_default=True,
    help="Manual anatomy curation CSV (applied if present).",
)
def match(data_dir: Path, wbbt: Path, out_dir: Path, curation: Path) -> None:
    """Resolve cell names to WBbt anatomy URIs; emit the match report. [Phase 2]"""
    from celegans_connectome_kg.ingest.neuron_graph import read_cells
    from celegans_connectome_kg.match.curation import load_curation
    from celegans_connectome_kg.match.matcher import (
        match_cells,
        summarize,
        write_report_csv,
        write_worklist_csv,
    )
    from celegans_connectome_kg.match.wbbt import WBBTIndex

    index = WBBTIndex.from_obograph(wbbt)
    cells = read_cells(data_dir / "neurons.json")
    curated = load_curation(curation) if curation.exists() else None
    matches = match_cells(cells, index, curated)
    counts = summarize(matches)

    report_path = out_dir / "match_report.csv"
    worklist_path = out_dir / "match_worklist.csv"
    write_report_csv(matches, report_path)
    write_worklist_csv(matches, cells, worklist_path)

    click.echo(f"WBBT terms indexed: {len(index.terms)}")
    if curated:
        click.echo(f"curated overrides: {len(curated)}")
    click.echo(f"cells:     {len(cells)}")
    for status in ("matched", "curated", "ambiguous", "unmatched"):
        click.echo(f"  {status:10} {counts.get(status, 0)}")
    click.echo(f"report:   {report_path}")
    click.echo(
        f"worklist: {worklist_path} ({counts.get('ambiguous', 0) + counts.get('unmatched', 0)} rows)"
    )


@main.command()
@click.option(
    "--data-dir",
    type=click.Path(exists=True, file_okay=False, path_type=Path),
    default=DEFAULT_NEURON_GRAPH_DIR,
    show_default=True,
    help="Pinned neuron-graph snapshot directory.",
)
@click.option(
    "--wbbt",
    type=click.Path(exists=True, dir_okay=False, path_type=Path),
    default=DEFAULT_WBBT_JSON,
    show_default=True,
    help="Pinned WBBT OBO-graph JSON.",
)
@click.option(
    "--out-dir",
    type=click.Path(file_okay=False, path_type=Path),
    default=DEFAULT_OUTPUT_DIR,
    show_default=True,
    help="Where to write the assembled data.",
)
@click.option(
    "--curation",
    type=click.Path(dir_okay=False, path_type=Path),
    default=DEFAULT_CURATION,
    show_default=True,
    help="Manual anatomy curation CSV (applied if present).",
)
@click.option(
    "--endpoint-cells",
    type=click.Path(dir_okay=False, path_type=Path),
    default=DEFAULT_ENDPOINT_CELLS,
    show_default=True,
    help="Stub cells for class-level connection endpoints (applied if present).",
)
@click.option(
    "--nt-curation",
    type=click.Path(dir_okay=False, path_type=Path),
    default=DEFAULT_NT_CURATION,
    show_default=True,
    help="Neurotransmitter corrections overriding neuron-graph nt (applied if present).",
)
@click.option(
    "--cook/--no-cook",
    "with_cook",
    default=True,
    show_default=True,
    help="Merge the Cook et al. 2019 male + hermaphrodite connectomes (sex-aware graph).",
)
def build(
    data_dir: Path,
    wbbt: Path,
    out_dir: Path,
    curation: Path,
    endpoint_cells: Path,
    nt_curation: Path,
    with_cook: bool,
) -> None:
    """Assemble LinkML data (cells, connections, datasets, evidence). [Phase 3]"""
    from celegans_connectome_kg.build.assemble import assemble

    cook_ok = with_cook and DEFAULT_COOK_XLSX.exists()
    from celegans_connectome_kg.export.rdf import write_json

    connectome, stats = assemble(
        data_dir,
        wbbt,
        curation if curation.exists() else None,
        endpoint_cells if endpoint_cells.exists() else None,
        nt_curation if nt_curation.exists() else None,
        cook_xlsx_path=DEFAULT_COOK_XLSX if cook_ok else None,
        cook_aliases_path=DEFAULT_COOK_ALIASES if cook_ok else None,
        cook_anatomy_path=DEFAULT_COOK_ANATOMY if cook_ok else None,
        cook_2020_edges_path=(
            DEFAULT_COOK_2020_EDGES if (with_cook and DEFAULT_COOK_2020_EDGES.exists()) else None
        ),
        bhatla_i2_path=DEFAULT_BHATLA_I2 if DEFAULT_BHATLA_I2.exists() else None,
        dauer_path=DEFAULT_DAUER if DEFAULT_DAUER.exists() else None,
        life_stage_path=DEFAULT_LIFE_STAGE if DEFAULT_LIFE_STAGE.exists() else None,
        neurotransmitter_path=(
            DEFAULT_NEUROTRANSMITTER if DEFAULT_NEUROTRANSMITTER.exists() else None
        ),
        atlas_only_cells_path=(
            DEFAULT_ATLAS_ONLY_CELLS if DEFAULT_ATLAS_ONLY_CELLS.exists() else None
        ),
        innexin_expr_path=DEFAULT_INNEXIN_EXPR if DEFAULT_INNEXIN_EXPR.exists() else None,
        innexin_gene_map_path=DEFAULT_INNEXIN_GENES if DEFAULT_INNEXIN_GENES.exists() else None,
        neuropeptide_dir=DEFAULT_NEUROPEPTIDE_DIR if DEFAULT_NEUROPEPTIDE_DIR.exists() else None,
        neuropeptide_pairs_path=(
            DEFAULT_NEUROPEPTIDE_PAIRS if DEFAULT_NEUROPEPTIDE_PAIRS.exists() else None
        ),
        neuropeptide_genes_path=(
            DEFAULT_NEUROPEPTIDE_GENES if DEFAULT_NEUROPEPTIDE_GENES.exists() else None
        ),
        neuropeptide_expression_path=(
            DEFAULT_NEUROPEPTIDE_EXPR if DEFAULT_NEUROPEPTIDE_EXPR.exists() else None
        ),
        monoamine_network_path=(
            DEFAULT_MONOAMINE_NETWORK if DEFAULT_MONOAMINE_NETWORK.exists() else None
        ),
        monoamine_pairs_path=(
            DEFAULT_MONOAMINE_PAIRS if DEFAULT_MONOAMINE_PAIRS.exists() else None
        ),
        monoamine_edge_pairs_path=(
            DEFAULT_MONOAMINE_EDGE_PAIRS if DEFAULT_MONOAMINE_EDGE_PAIRS.exists() else None
        ),
        monoamine_genes_path=(
            DEFAULT_MONOAMINE_GENES if DEFAULT_MONOAMINE_GENES.exists() else None
        ),
        monoamine_expression_path=(
            DEFAULT_MONOAMINE_EXPR if DEFAULT_MONOAMINE_EXPR.exists() else None
        ),
        monoamine_ionotropic_genes_path=(
            DEFAULT_MONOAMINE_IONOTROPIC_GENES
            if DEFAULT_MONOAMINE_IONOTROPIC_GENES.exists()
            else None
        ),
        monoamine_ionotropic_expression_path=(
            DEFAULT_MONOAMINE_IONOTROPIC_EXPR
            if DEFAULT_MONOAMINE_IONOTROPIC_EXPR.exists()
            else None
        ),
        ionotropic_receptor_genes_path=(
            DEFAULT_IONOTROPIC_RECEPTOR_GENES
            if DEFAULT_IONOTROPIC_RECEPTOR_GENES.exists()
            else None
        ),
        ionotropic_receptor_expression_path=(
            DEFAULT_IONOTROPIC_RECEPTOR_EXPR if DEFAULT_IONOTROPIC_RECEPTOR_EXPR.exists() else None
        ),
        morillo_male_ionotropic_expression_path=(
            DEFAULT_MORILLO_MALE_IONOTROPIC_EXPR
            if DEFAULT_MORILLO_MALE_IONOTROPIC_EXPR.exists()
            else None
        ),
        muscle_ionotropic_expression_path=(
            DEFAULT_MUSCLE_IONOTROPIC_EXPR if DEFAULT_MUSCLE_IONOTROPIC_EXPR.exists() else None
        ),
        gene_expr_xlsx_path=(
            DEFAULT_GENE_EXPR_XLSX
            if (DEFAULT_GENE_EXPR_XLSX.exists() and DEFAULT_GENE_MAP.exists())
            else None
        ),
        gene_map_path=DEFAULT_GENE_MAP if DEFAULT_GENE_MAP.exists() else None,
        morillo_genes_path=DEFAULT_MORILLO_GENES if DEFAULT_MORILLO_GENES.exists() else None,
        morillo_herm_expression_path=(
            DEFAULT_MORILLO_HERM_EXPR if DEFAULT_MORILLO_HERM_EXPR.exists() else None
        ),
        morillo_male_expression_path=(
            DEFAULT_MORILLO_MALE_EXPR if DEFAULT_MORILLO_MALE_EXPR.exists() else None
        ),
        morillo_receptor_genes_path=(
            DEFAULT_MORILLO_RECEPTOR_GENES if DEFAULT_MORILLO_RECEPTOR_GENES.exists() else None
        ),
        morillo_herm_receptor_expression_path=(
            DEFAULT_MORILLO_HERM_RECEPTOR_EXPR
            if DEFAULT_MORILLO_HERM_RECEPTOR_EXPR.exists()
            else None
        ),
        morillo_male_receptor_expression_path=(
            DEFAULT_MORILLO_MALE_RECEPTOR_EXPR
            if DEFAULT_MORILLO_MALE_RECEPTOR_EXPR.exists()
            else None
        ),
        morillo_groupings_path=(
            DEFAULT_MORILLO_GROUPINGS if DEFAULT_MORILLO_GROUPINGS.exists() else None
        ),
        yim_contactome_path=(DEFAULT_YIM_CONTACTOME if DEFAULT_YIM_CONTACTOME.exists() else None),
        brittin_l4_contactome_path=(
            DEFAULT_BRITTIN_L4_CONTACTOME if DEFAULT_BRITTIN_L4_CONTACTOME.exists() else None
        ),
        brittin_adult_contactome_path=(
            DEFAULT_BRITTIN_ADULT_CONTACTOME if DEFAULT_BRITTIN_ADULT_CONTACTOME.exists() else None
        ),
        ghaddar_atlas_path=(DEFAULT_GHADDAR_ATLAS if DEFAULT_GHADDAR_ATLAS.exists() else None),
        growth_factor_genes_path=(DEFAULT_GF_GENES if DEFAULT_GF_GENES.exists() else None),
        growth_factor_pairs_path=(DEFAULT_GF_PAIRS if DEFAULT_GF_PAIRS.exists() else None),
        growth_factor_edges_path=(DEFAULT_GF_EDGES if DEFAULT_GF_EDGES.exists() else None),
        curated_male_monoamine_edges_path=(
            DEFAULT_MALE_MONOAMINE_EDGES if DEFAULT_MALE_MONOAMINE_EDGES.exists() else None
        ),
    )
    out_path = out_dir / "connectome.json"
    write_json(connectome, out_path)

    click.echo(f"cells:       {stats.cells} ({stats.cells_with_anatomy} with WBBT anatomy)")
    if cook_ok:
        click.echo(f"  by sex:      {stats.cells_by_sex}")
        click.echo(f"  datasets:    {stats.datasets_by_sex}")
    click.echo(f"datasets:    {stats.datasets}")
    if stats.genes:
        click.echo(f"genes:       {stats.genes}  ({stats.gene_expressions} cell-gene expressions)")
    click.echo(f"connections: {stats.connections}")
    for t in ("chemical", "gap_junction", "functional"):
        click.echo(f"  {t:13} {stats.connections_by_type.get(t, 0)}")
    if stats.predicted_synapse_signs:
        click.echo(f"predicted chemical-synapse sign: {stats.predicted_synapse_signs}")
    if stats.predicted_synapse_signs_male:
        click.echo(f"predicted chemical-synapse sign (male): {stats.predicted_synapse_signs_male}")
    if stats.predicted_synapse_signs_muscle:
        click.echo(f"predicted NMJ sign (muscle): {stats.predicted_synapse_signs_muscle}")
    if stats.predicted_synapse_signs_muscle_male:
        click.echo(
            f"predicted NMJ sign (muscle, male): {stats.predicted_synapse_signs_muscle_male}"
        )
    if stats.unknown_connection_cells:
        click.echo(
            f"note: {stats.unknown_connection_cells} connection endpoints not in the cell list"
        )
    click.echo(f"wrote: {out_path}")


@main.command()
@click.option(
    "--in",
    "in_path",
    type=click.Path(exists=True, dir_okay=False, path_type=Path),
    default=DEFAULT_OUTPUT_DIR / "connectome.json",
    show_default=True,
    help="LinkML-native JSON produced by `cckg build`.",
)
@click.option(
    "--out-dir",
    type=click.Path(file_okay=False, path_type=Path),
    default=DEFAULT_OUTPUT_DIR,
    show_default=True,
    help="Where to write the serialized graph.",
)
@click.option(
    "--wbbt",
    type=click.Path(exists=True, dir_okay=False, path_type=Path),
    default=DEFAULT_WBBT_JSON,
    show_default=True,
    help="Pinned WBBT OBO-graph JSON (for the class anatomy map).",
)
@click.option(
    "--class-curation",
    type=click.Path(dir_okay=False, path_type=Path),
    default=DEFAULT_CLASS_CURATION,
    show_default=True,
    help="Manual cell-class anatomy curation CSV (applied if present).",
)
def export(in_path: Path, out_dir: Path, wbbt: Path, class_curation: Path) -> None:
    """Serialize RDF/OWL and the neuron-graph JSON projection. [Phase 3]"""
    import json

    from celegans_connectome_kg.export.neuron_graph_json import (
        anatomy_labels_map,
        anatomy_terms_map,
        cell_sexes_map,
        cells_projection,
        connections_projection,
        kg_connections_map,
        dauer_cells_projection,
        dauer_connections_projection,
        dauer_dataset,
        male_cells_projection,
        male_neuropeptide_cells_projection,
        male_neuropeptide_connections_projection,
        male_neuropeptide_database_cells,
        male_neuropeptide_datasets,
        monoamine_cells_projection,
        monoamine_connections_projection,
        monoamine_database_cells,
        monoamine_datasets,
        monoamine_pairs_map,
        neuropeptide_cells_projection,
        neuropeptide_connections_projection,
        neuropeptide_database_cells,
        neuropeptide_datasets,
        neuropeptide_pairs_map,
        pharynx_cells_projection,
        pharynx_connections_projection,
        pharynx_database_cells,
        pharynx_dataset,
        male_connections_projection,
        male_dataset,
        pharyngeal_cells,
        wormatlas_links_map,
    )
    from celegans_connectome_kg.export.rdf import load_json, write_turtle
    from celegans_connectome_kg.match.curation import (
        load_class_curation,
        load_wormatlas_urls,
    )
    from celegans_connectome_kg.match.wbbt import WBBTIndex

    connectome = load_json(in_path)

    ttl_path = out_dir / "connectome.ttl"
    write_turtle(connectome, ttl_path)
    click.echo(f"wrote: {ttl_path}")

    ng_dir = out_dir / "neuron-graph"
    ng_dir.mkdir(parents=True, exist_ok=True)
    cells = cells_projection(connectome)
    connections = connections_projection(connectome)
    (ng_dir / "cells.json").write_text(json.dumps(cells, indent=2))
    (ng_dir / "connections.json").write_text(json.dumps(connections, indent=2))
    click.echo(f"wrote: {ng_dir}/cells.json ({len(cells)} cells)")
    click.echo(f"wrote: {ng_dir}/connections.json ({len(connections)} connections)")

    curated = load_class_curation(class_curation) if class_curation.exists() else None
    wbbt_index = WBBTIndex.from_obograph(wbbt)
    terms = anatomy_terms_map(connectome, wbbt_index, curated)
    (ng_dir / "anatomy_terms.json").write_text(json.dumps(terms, indent=1))
    click.echo(f"wrote: {ng_dir}/anatomy_terms.json ({len(terms)} name→WBbt)")

    labels = anatomy_labels_map(terms, wbbt_index)
    (ng_dir / "anatomy_labels.json").write_text(json.dumps(labels, indent=1))
    click.echo(f"wrote: {ng_dir}/anatomy_labels.json ({len(labels)} WBbt→label)")

    pharynx = pharyngeal_cells(connectome, wbbt)
    (ng_dir / "pharyngeal_cells.json").write_text(json.dumps(pharynx, indent=1))
    click.echo(f"wrote: {ng_dir}/pharyngeal_cells.json ({len(pharynx)} pharyngeal cells)")

    sexes = cell_sexes_map(connectome)
    (ng_dir / "cell_sexes.json").write_text(json.dumps(sexes, indent=1))
    click.echo(f"wrote: {ng_dir}/cell_sexes.json ({len(sexes)} cell→sexes)")

    pharynx_db = pharynx_database_cells(connectome)
    (ng_dir / "pharynx_cells.json").write_text(json.dumps(pharynx_db, indent=1))
    click.echo(f"wrote: {ng_dir}/pharynx_cells.json ({len(pharynx_db)} pharynx-database nodes)")

    np_db = neuropeptide_database_cells(connectome)
    (ng_dir / "np_cells.json").write_text(json.dumps(np_db, indent=1))
    click.echo(f"wrote: {ng_dir}/np_cells.json ({len(np_db)} neuropeptide-database nodes)")

    # NPP-GPCR pair attribution for the cell-info neuropeptide sections (which pairs mediate an edge).
    np_edge_pairs = DEFAULT_NEUROPEPTIDE_DIR / "mechanistic" / "edge_pairs.csv"
    if getattr(connectome, "neuropeptide_receptor_pairs", None) and np_edge_pairs.exists():
        np_pairs = neuropeptide_pairs_map(connectome, np_edge_pairs)
        (ng_dir / "np_pairs.json").write_text(json.dumps(np_pairs))
        click.echo(
            f"wrote: {ng_dir}/np_pairs.json ({len(np_pairs['pairs'])} pairs,"
            f" {sum(len(t) for t in np_pairs['conn'].values())} class edges)"
        )

    # Monoamine->receptor pair attribution for the cell-info monoamine sections (which pairs
    # mediate an edge). Mirrors np_pairs.json.
    ma_edge_pairs = DEFAULT_MONOAMINE_DIR / "mechanistic" / "edge_pairs.csv"
    if getattr(connectome, "monoamine_receptor_pairs", None) and ma_edge_pairs.exists():
        ma_pairs = monoamine_pairs_map(connectome, ma_edge_pairs)
        (ng_dir / "ma_pairs.json").write_text(json.dumps(ma_pairs))
        click.echo(
            f"wrote: {ng_dir}/ma_pairs.json ({len(ma_pairs['pairs'])} pairs,"
            f" {sum(len(t) for t in ma_pairs['conn'].values())} class edges)"
        )

    # Full class-level connectivity for the cell-info "Connections (knowledge graph)" panel —
    # every KG dataset, unfiltered by the viz's per-type weight threshold. Compact (no indent).
    kg_conn = kg_connections_map(connectome)
    (ng_dir / "kg_connections.json").write_text(json.dumps(kg_conn, separators=(",", ":")))
    click.echo(
        f"wrote: {ng_dir}/kg_connections.json ({len(kg_conn['conn'])} classes,"
        f" {len(kg_conn['datasets'])} datasets)"
    )

    male_atlas = (
        load_wormatlas_urls(DEFAULT_COOK_WORMATLAS) if DEFAULT_COOK_WORMATLAS.exists() else {}
    )
    atlas = wormatlas_links_map(connectome, male_atlas)
    (ng_dir / "wormatlas_links.json").write_text(json.dumps(atlas, indent=1))
    click.echo(f"wrote: {ng_dir}/wormatlas_links.json ({len(atlas)} name→WormAtlas)")

    # Male viz projection (M6): the male connectome as a "male" neuron-graph database.
    male_cells = male_cells_projection(connectome)
    if male_cells:
        ng_male = out_dir / "neuron-graph-male"
        ng_male.mkdir(parents=True, exist_ok=True)
        male_conns = male_connections_projection(connectome)
        (ng_male / "cells.json").write_text(json.dumps(male_cells, indent=2))
        (ng_male / "connections.json").write_text(json.dumps(male_conns, indent=2))
        (ng_male / "datasets.json").write_text(json.dumps([male_dataset()], indent=2))
        click.echo(
            f"wrote: {ng_male}/ (male: {len(male_cells)} cells, {len(male_conns)} connections)"
        )

    # Pharynx viz projection: the Cook 2020 pharyngeal connectome as a "pharynx" database.
    pharynx_cells = pharynx_cells_projection(connectome)
    if pharynx_cells:
        ng_pharynx = out_dir / "neuron-graph-pharynx"
        ng_pharynx.mkdir(parents=True, exist_ok=True)
        pharynx_conns = pharynx_connections_projection(connectome)
        (ng_pharynx / "cells.json").write_text(json.dumps(pharynx_cells, indent=2))
        (ng_pharynx / "connections.json").write_text(json.dumps(pharynx_conns, indent=2))
        (ng_pharynx / "datasets.json").write_text(json.dumps([pharynx_dataset()], indent=2))
        click.echo(
            f"wrote: {ng_pharynx}/ (pharynx: {len(pharynx_cells)} cells,"
            f" {len(pharynx_conns)} connections)"
        )

    # Dauer viz projection: the Yim 2024 dauer connectome, folded into the "head" life-stage series.
    dauer_cells = dauer_cells_projection(connectome)
    if dauer_cells:
        ng_dauer = out_dir / "neuron-graph-dauer"
        ng_dauer.mkdir(parents=True, exist_ok=True)
        dauer_conns = dauer_connections_projection(connectome)
        (ng_dauer / "cells.json").write_text(json.dumps(dauer_cells, indent=2))
        (ng_dauer / "connections.json").write_text(json.dumps(dauer_conns, indent=2))
        (ng_dauer / "datasets.json").write_text(json.dumps([dauer_dataset()], indent=2))
        click.echo(
            f"wrote: {ng_dauer}/ (dauer: {len(dauer_cells)} cells, {len(dauer_conns)} connections)"
        )

    # Neuropeptide viz projection: the Ripoll-Sánchez 2023 predicted neuropeptidergic network,
    # surfaced as an opt-in "np" edge datatype on the whole-animal "complete" database.
    np_cells = neuropeptide_cells_projection(connectome)
    np_conns = neuropeptide_connections_projection(connectome)
    if np_conns:
        ng_np = out_dir / "neuron-graph-neuropeptide"
        ng_np.mkdir(parents=True, exist_ok=True)
        (ng_np / "cells.json").write_text(json.dumps(np_cells, indent=2))
        (ng_np / "connections.json").write_text(json.dumps(np_conns, indent=2))
        (ng_np / "datasets.json").write_text(json.dumps(neuropeptide_datasets(), indent=2))
        click.echo(
            f"wrote: {ng_np}/ (neuropeptide: {len(np_cells)} cells, {len(np_conns)} connections)"
        )

    # Monoamine viz projection: the Ripoll-Sánchez 2023 predicted aminergic network ("ma" datatype).
    ma_cells = monoamine_cells_projection(connectome)
    ma_conns = monoamine_connections_projection(connectome)
    if ma_conns:
        ng_ma = out_dir / "neuron-graph-monoamine"
        ng_ma.mkdir(parents=True, exist_ok=True)
        (ng_ma / "cells.json").write_text(json.dumps(ma_cells, indent=2))
        (ng_ma / "connections.json").write_text(json.dumps(ma_conns, indent=2))
        (ng_ma / "datasets.json").write_text(json.dumps(monoamine_datasets(), indent=2))
        click.echo(
            f"wrote: {ng_ma}/ (monoamine: {len(ma_cells)} cells, {len(ma_conns)} connections)"
        )
        ma_db = monoamine_database_cells(connectome)
        (ng_dir / "monoamine_cells.json").write_text(json.dumps(ma_db, indent=1))
        click.echo(f"wrote: {ng_dir}/monoamine_cells.json ({len(ma_db)} monoamine-database nodes)")

    # Male neuropeptide viz projection: the DERIVED male long-range neuropeptide connectome (Phase C),
    # its own "np_male" database with the shared "np" datatype — the male counterpart to the Ripoll
    # hermaphrodite network, carrying male-specific neurons.
    male_np_conns = male_neuropeptide_connections_projection(connectome)
    if male_np_conns:
        ng_male_np = out_dir / "neuron-graph-male-neuropeptide"
        ng_male_np.mkdir(parents=True, exist_ok=True)
        male_np_cells = male_neuropeptide_cells_projection(connectome)
        (ng_male_np / "cells.json").write_text(json.dumps(male_np_cells, indent=2))
        (ng_male_np / "connections.json").write_text(json.dumps(male_np_conns, indent=2))
        (ng_male_np / "datasets.json").write_text(
            json.dumps(male_neuropeptide_datasets(), indent=2)
        )
        click.echo(
            f"wrote: {ng_male_np}/ (male neuropeptide: {len(male_np_cells)} cells,"
            f" {len(male_np_conns)} connections)"
        )
        male_np_db = male_neuropeptide_database_cells(connectome)
        (ng_dir / "male_np_cells.json").write_text(json.dumps(male_np_db, indent=1))
        click.echo(f"wrote: {ng_dir}/male_np_cells.json ({len(male_np_db)} male-NP-database nodes)")


@main.command()
@click.option(
    "--ttl",
    type=click.Path(exists=True, dir_okay=False, path_type=Path),
    default=DEFAULT_OUTPUT_DIR / "connectome.ttl",
    show_default=True,
    help="RDF/Turtle produced by `cckg export`.",
)
@click.option(
    "--json",
    "json_path",
    type=click.Path(dir_okay=False, path_type=Path),
    default=DEFAULT_OUTPUT_DIR / "connectome.json",
    show_default=True,
    help="Build JSON to cross-check counts against (optional).",
)
def verify(ttl: Path, json_path: Path) -> None:
    """Load the RDF into Oxigraph; check counts and run sample SPARQL. [Phase 4]"""
    from celegans_connectome_kg.verify.sparql import (
        count_summary,
        load_turtle,
        rows,
        sample_queries,
    )

    store = load_turtle(ttl)
    counts = count_summary(store)
    click.echo(f"loaded {len(store)} triples from {ttl}")
    for key, value in counts.items():
        click.echo(f"  {key:20} {value}")

    if json_path.exists():
        from celegans_connectome_kg.export.rdf import load_json

        connectome = load_json(json_path)
        expected = {
            "cells": len(connectome.cells),
            "datasets": len(connectome.datasets),
            "connections": len(connectome.connections),
        }
        ok = all(counts[k] == v for k, v in expected.items())
        click.echo(f"count cross-check vs {json_path.name}: {'PASS' if ok else 'FAIL'}")
        if not ok:
            for k, v in expected.items():
                if counts[k] != v:
                    raise click.ClickException(f"{k}: RDF {counts[k]} != JSON {v}")

    click.echo("sample queries:")
    for name, query in sample_queries().items():
        result = rows(store, query)
        preview = result[0] if result else {}
        click.echo(f"  {name:28} {len(result)} rows; first: {preview}")


if __name__ == "__main__":
    main()
