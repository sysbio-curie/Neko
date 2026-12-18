"""
Connection strategies for NeKo networks.

This module contains high-level strategies for connecting nodes in a Network object.
Each function should accept a Network instance as the first argument.
"""
import logging
from itertools import combinations
from typing import List, Optional, Union

import pandas as pd
from typing_extensions import Literal

from .._methods.enrichment_methods import Connections
from .tools import consolidate_edges, is_connected
from .strategy_options import (
    PathPolicy,
    ReusePolicy,
    UNSET,
    resolve_connection_policies,
)

from .history import (construction_operation, effective_parameters, inclusion,
                      unique_edges, provenance)

logger = logging.getLogger(__name__)


def _node_identifiers(nodes: pd.DataFrame) -> pd.Series:
    """Return each node's edge identifier, with a label fallback."""

    return nodes["Uniprot"].where(
        nodes["Uniprot"].notna(),
        nodes["Genesymbol"],
    )


def _remove_nodes(network, nodes: pd.DataFrame) -> bool:
    """Remove rows and report whether the node count decreased."""

    previous_count = len(network.nodes)

    for node in _node_identifiers(nodes).dropna().tolist():
        network.remove_node(node)

    made_progress = len(network.nodes) < previous_count

    if not made_progress:
        logger.warning(
            'Stopped disconnected-node cleanup because no removable '
            'identifier was found.',
        )

    return made_progress


@construction_operation
def connect_nodes(network, only_signed: bool = False, consensus_only: bool = False, *, loops: bool = False) -> None:
    """
    Add resource interactions between current nodes; opt into self-loops.

    ``loops=False`` skips adding self-loop edges. Existing edges are retained.
    """
    interactions = []
    effective_parameters(network, selected_nodes=network.nodes["Uniprot"].tolist())

    def select_edge_if_present_and_signed(node1, node2):
        interaction = network._connect.find_interactions(node1, node2)
        if not interaction.empty and (
            not only_signed
            or network.check_sign(interaction, consensus_only) != "undefined"
        ):
            interactions.append(interaction)
            inclusion(network, node1, node2, {"kind": "induced_subgraph"})

    if loops:
        for node in network.nodes["Uniprot"]:
            select_edge_if_present_and_signed(node, node)

    for node1, node2 in combinations(network.nodes["Uniprot"], 2):
        select_edge_if_present_and_signed(node1, node2)
        select_edge_if_present_and_signed(node2, node1)

    if interactions:
        network._add_resource_interactions(
            pd.concat(interactions, ignore_index=True),
        )
    return

@construction_operation
def connect_subgroup(network, group, maxlen: int = 1, only_signed: bool = False, consensus: bool = False) -> None:
    """
    Connect all nodes in a subgroup by finding paths between all pairs and adding them to the network.
    """
    # Identifier resolution and path construction both iterate over the group.
    group = list(group)
    # A canonical protein from one provider must not prevent resolution of a
    # site alias from another. Classify and resolve each identifier separately.
    uniprot_gene_list = [
        network.mapping_node_identifier(node)[2]
        if network.check_gene_list_format([node]) else node
        for node in group
    ]
    effective_parameters(network, resolved_group=uniprot_gene_list)
    if len(uniprot_gene_list) == 1:
        print("Number of node insufficient to create connection")
    else:
        for node1, node2 in combinations(uniprot_gene_list, 2):
            i = 0
            paths_in = []
            paths_out = []
            while i <= maxlen:
                if not paths_out:
                    paths_out = network._connect.find_paths(node1, node2, maxlen=i, only_signed=only_signed, consensus=consensus)
                if not paths_in:
                    paths_in = network._connect.find_paths(node2, node1, maxlen=i, only_signed=only_signed, consensus=consensus)
                if (not paths_in or not paths_out) and i <= maxlen:
                    i += 1
                if ((paths_in or paths_out) and i > maxlen) or (paths_in and paths_out):
                    paths = paths_out + paths_in
                    network._add_paths_to_edge_list(paths)
                    break
    return

@construction_operation
def connect_component(network, comp_A, comp_B, maxlen: int = 2, mode: Literal['OUT', 'IN', 'ALL'] = 'OUT', only_signed: bool = False, consensus: bool = False) -> None:
    """
    Connect subcomponents of a network using the specified mode and add paths to the network.
    """
    if mode == "IN":
        paths = network._connect.find_paths(comp_B, comp_A, maxlen=maxlen, only_signed=only_signed, consensus=consensus)
    elif mode == "OUT":
        paths = network._connect.find_paths(comp_A, comp_B, maxlen=maxlen, only_signed=only_signed, consensus=consensus)
    elif mode == "ALL":
        paths = network._connect.find_paths(comp_A, comp_B, maxlen=maxlen, only_signed=only_signed, consensus=consensus) + \
                network._connect.find_paths(comp_B, comp_A, maxlen=maxlen, only_signed=only_signed, consensus=consensus)
    else:
        print("The only accepted modes are IN, OUT or ALL, please check the syntax")
        return
    network._add_paths_to_edge_list(paths)
    all_nodes = set(network.nodes['Uniprot'].values)
    set_a = set(comp_A)
    set_b = set(comp_B)
    set_c = list(all_nodes.difference(set_a).difference(set_b))
    if len(set_c) > 0:
        connect_subgroup(network, set_c, only_signed=only_signed, maxlen=maxlen, consensus=consensus)
    return

@construction_operation
def connect_to_upstream_nodes(network, nodes_to_connect=None, depth: int = 1, rank: int = 1, only_signed: bool = True, consensus: bool = False) -> None:
    """
    Connect provided nodes to their upstream nodes in the network.
    """
    if nodes_to_connect is None:
        nodes_to_connect = network.nodes["Uniprot"].tolist()
    effective_parameters(network, nodes_to_connect=nodes_to_connect, sign_filter_applied=False)
    cascades = network._connect.find_upstream_cascades(nodes_to_connect, depth, rank)
    # No need to filter cascades, as sign filtering is handled in Connections if needed
    network._add_cascade_to_edge_list(cascades)
    network.edges = unique_edges(network.edges)
    return

@construction_operation
def connect_genes_to_phenotype(
        network,
        phenotype: str = None,
        id_accession: str = None,
        sub_genes: list = None,
        maxlen: int = 2,
        only_signed: bool = False,
        compress: bool = False,
        taxon_id=9606,
        include_descendants: bool = False,
        exclude_automatic_assertions: bool = False,
    ) -> None:
    """
    Connect a network to GO-associated genes and optionally compress them.

    GO-provided UniProt identifiers are used directly. Gene-symbol mapping is
    retained only as a fallback for associations in another identifier space.
    """
    id_accession = network._ontology.resolve_accession(
        phenotype=phenotype,
        id_accession=id_accession,
    )
    effective_parameters(network, id_accession=id_accession)
    term = network._ontology.get_term(id_accession)
    go_genes = network._ontology.fetch_go_genes(
        id_accession,
        taxon_id=taxon_id,
        include_descendants=include_descendants,
        exclude_automatic_assertions=exclude_automatic_assertions,
    )
    if not go_genes:
        logger.warning(
            "No genes associated with %s for taxon %s.",
            term.go_id,
            taxon_id,
        )
        return

    uniprot_genes = []
    for gene in go_genes:
        uniprot = None
        if gene.gene_id and gene.gene_id.startswith("UniProtKB:"):
            uniprot = gene.gene_id.split(":", 1)[1]
        if uniprot is None and gene.symbol:
            uniprot = network.mapping_node_identifier(gene.symbol)[2]
        if uniprot is None:
            logger.warning(
                "Skipping GO gene without a usable network identifier: %s",
                gene.gene_id or gene.symbol,
            )
            continue
        uniprot_genes.append(uniprot)

    if not uniprot_genes:
        logger.warning(
            "No genes associated with %s could be mapped to network IDs.",
            term.go_id,
        )
        return

    uniprot_gene_list = []
    if sub_genes:
        for gene in sub_genes:
            _, _, uniprot = network.mapping_node_identifier(gene)
            uniprot_gene_list.append(uniprot or gene)

    source_uniprot = (
        uniprot_gene_list
        if uniprot_gene_list
        else network.nodes["Uniprot"].dropna().tolist()
    )
    unique_uniprot = set(uniprot_genes) - set(source_uniprot)
    effective_parameters(network, selected_go_genes=sorted(set(uniprot_genes)),
                         resolved_source_nodes=source_uniprot)
    connect_component(
        network,
        source_uniprot,
        sorted(unique_uniprot),
        mode="OUT",
        maxlen=maxlen,
        only_signed=only_signed,
    )
    if compress:
        phenotype_modified = term.label.replace(" ", "_")
        compressed_node_mask = network.nodes['Uniprot'].isin(unique_uniprot)
        has_compressed_nodes = compressed_node_mask.any()

        network.nodes = network.nodes.loc[~compressed_node_mask].copy()
        for _, edge in network.edges.iterrows():
            if edge['source'] in unique_uniprot or edge['target'] in unique_uniprot:
                inclusion(network, phenotype_modified if edge['source'] in unique_uniprot else edge['source'],
                          phenotype_modified if edge['target'] in unique_uniprot else edge['target'],
                          {"kind": "ontology_compression", "go_id": term.go_id,
                           "original_edge": [edge['source'], edge['target']]})
        for column in ['source', 'target']:
            network.edges[column] = network.edges[column].replace(
                dict.fromkeys(unique_uniprot, phenotype_modified),
            )

        common_genes = set(uniprot_genes).intersection(source_uniprot)
        if has_compressed_nodes or common_genes:
            phenotype_node = pd.DataFrame([{
                'Genesymbol': phenotype_modified,
                'Uniprot': phenotype_modified,
                'Type': 'phenotype',
            }])
            network.nodes = pd.concat(
                [network.nodes, phenotype_node],
                ignore_index=True,
            )
            network.nodes = network.nodes.drop_duplicates(
                subset=['Genesymbol', 'Uniprot'],
            ).reset_index(drop=True)

        if common_genes:
            go_edges = pd.DataFrame({
                'source': sorted(common_genes),
                'target': phenotype_modified,
                'Type': 'gene ontology association',
                'Effect': 'stimulation',
                'References': f'Gene Ontology: {term.go_id}',
            })
            go_edges['Provenance'] = [provenance(row, 'resource', 'Gene Ontology') for row in go_edges.to_dict('records')]
            for source in sorted(common_genes):
                inclusion(network, source, phenotype_modified, {"kind": "ontology_association", "go_id": term.go_id})
            network.edges = pd.concat(
                [network.edges, go_edges],
                ignore_index=True,
            )

        network.edges = consolidate_edges(network.edges)

        if hasattr(network, 'sync_nodes_from_df'):
            network.sync_nodes_from_df()
        if hasattr(network, 'sync_edges_from_df'):
            network.sync_edges_from_df()
    return

@construction_operation
def connect_network_radially(network, max_len: int = 1, direction: Literal['OUT', 'IN', None] = None, loops: bool = False, consensus: bool = False, only_signed: bool = True) -> None:
    """
    Connect all nodes of a network in a radial manner.
    """
    initial_nodes = network.initial_nodes
    initial_nodes_set = {
        identifier
        for node in initial_nodes
        if (identifier := network.mapping_node_identifier(node)[2]) is not None
    }
    effective_parameters(network, resolved_initial_nodes=sorted(initial_nodes_set))
    i = 0
    source_nodes = initial_nodes_set
    target_nodes = initial_nodes_set
    while i < max_len:
        new_nodes = []
        if direction == 'OUT' or direction is None:
            for source in source_nodes:
                target_neighs = network._connect.find_target_neighbours(source)
                if source in target_neighs and not loops:
                    target_neighs.remove(source)
                target_paths = [(source, node) for node in target_neighs if (not only_signed or network._connect.is_signed_edge(source, node, consensus))]
                network._add_paths_to_edge_list(target_paths)
                target_neighs_filtered = [path[1] for path in target_paths]
                target_neighs_filtered = [node for node in target_neighs_filtered if node not in initial_nodes_set]
                new_nodes.extend(target_neighs_filtered)
            source_nodes = new_nodes
        new_nodes = []
        if direction == 'IN' or direction is None:
            for target in target_nodes:
                source_neighs = network._connect.find_source_neighbours(target)
                if target in source_neighs and not loops:
                    source_neighs.remove(target)
                source_paths = [(node, target) for node in source_neighs if (not only_signed or network._connect.is_signed_edge(node, target, consensus))]
                network._add_paths_to_edge_list(source_paths)
                source_neighs_filtered = [path[0] for path in source_paths]
                source_neighs_filtered = [node for node in source_neighs_filtered if node not in initial_nodes_set]
                new_nodes.extend(source_neighs_filtered)
            target_nodes = new_nodes
        i += 1
    # Remove disconnected nodes
    target_nodes_set = set(network.edges["target"].unique())
    source_nodes_set = set(network.edges["source"].unique())
    node_identifiers = _node_identifiers(network.nodes)
    disconnected_nodes = network.nodes[
        ~node_identifiers.isin(initial_nodes_set) & (
            ~node_identifiers.isin(target_nodes_set)
            | ~node_identifiers.isin(source_nodes_set)
        )
    ]
    while not disconnected_nodes.empty:
        if not _remove_nodes(network, disconnected_nodes):
            break
        target_nodes_set = set(network.edges["target"].unique())
        source_nodes_set = set(network.edges["source"].unique())
        node_identifiers = _node_identifiers(network.nodes)
        disconnected_nodes = network.nodes[
            ~node_identifiers.isin(initial_nodes_set) & (
                ~node_identifiers.isin(target_nodes_set)
                | ~node_identifiers.isin(source_nodes_set)
            )
        ]
    return

@construction_operation
def connect_as_atopo(network, strategy: Literal['radial', 'complete', None] = None, max_len: int = 1, loops: bool = False, outputs=None, only_signed: bool = True, consensus: bool = False) -> None:
    """
    Connect nodes topologically, excluding self-loop edges unless loops is True.
    """
    def remove_disallowed_self_loops():
        if not loops:
            self_loops = network.edges['source'] == network.edges['target']
            if self_loops.any():
                # Stored endpoints may be gene symbols rather than accessions.
                # Do not translate them again through remove_edge().
                network.edges = network.edges.loc[~self_loops].reset_index(drop=True)
                network.sync_edges_from_df()

    initial_nodes = [
        identifier
        for node in network.initial_nodes
        if (identifier := network.mapping_node_identifier(node)[2]) is not None
    ]
    initial_nodes_set = set(initial_nodes)
    effective_parameters(network, resolved_initial_nodes=initial_nodes, max_upstream_depth=4)
    if strategy == 'radial':
        connect_network_radially(network, max_len, direction=None, loops=loops, consensus=consensus, only_signed=only_signed)
    elif strategy == 'complete':
        network.complete_connection(
            maxlen=max_len,
            path_policy="all_bounded",
            reuse_policy="discovered_paths",
            only_signed=only_signed,
            consensus=consensus,
            loops=loops,
        )
    remove_disallowed_self_loops()
    starting_nodes = set(_node_identifiers(network.nodes).dropna())
    if outputs is None:
        return

    outputs_uniprot = []
    invalid_outputs = []

    for node in outputs:
        if network.add_node(node):
            identifier = network.mapping_node_identifier(node)[2]

            if identifier is not None:
                outputs_uniprot.append(identifier)
                continue

        invalid_outputs.append(node)

    if invalid_outputs:
        logger.warning(
            'Ignoring output nodes without a usable resource identifier: %s',
            ', '.join(map(str, invalid_outputs)),
        )

    if not outputs_uniprot:
        logger.warning('No valid output nodes were available for connection.')
        return

    depth = 1
    while not is_connected(network):
        connect_to_upstream_nodes(network, outputs_uniprot, depth=depth, rank=len(outputs_uniprot), only_signed=only_signed, consensus=consensus)
        remove_disallowed_self_loops()
        new_nodes = set(network.nodes["Uniprot"].tolist()) - starting_nodes
        new_nodes = new_nodes - set(outputs_uniprot)
        for node in new_nodes:
            if node not in network.edges["target"].unique():
                network.remove_node(node)
        if depth == 4:
            print("Current depth is 4, stopping the process")
            break
        depth += 1
    network.edges = unique_edges(network.edges)
    target_nodes_set = set(network.edges["target"].unique())
    node_identifiers = _node_identifiers(network.nodes)
    disconnected_nodes = network.nodes[
        ~node_identifiers.isin(initial_nodes_set)
        & ~node_identifiers.isin(target_nodes_set)
    ]
    while not disconnected_nodes.empty:
        if not _remove_nodes(network, disconnected_nodes):
            break
        target_nodes_set = set(network.edges["target"].unique())
        node_identifiers = _node_identifiers(network.nodes)
        disconnected_nodes = network.nodes[
            ~node_identifiers.isin(initial_nodes_set)
            & ~node_identifiers.isin(target_nodes_set)
        ]
    return

@construction_operation
def complete_connection(network,
                        maxlen: Optional[int] = 2,
                        algorithm=UNSET,
                        minimal=UNSET,
                        only_signed: bool = False,
                        consensus: bool = False,
                        connect_with_bias=UNSET,
                        *,
                        path_policy: Optional[PathPolicy] = None,
                        reuse_policy: Optional[ReusePolicy] = None,
                        loops: bool = False,
                        _warning_stacklevel: int = 3,
                        ) -> None:
    """
    Greedily complete every original seed pair in both directed orientations.

    ``path_policy`` controls which resource paths are selected when the
    working graph lacks a connection. ``reuse_policy`` controls whether later
    searches see no additions, explicitly discovered paths, or the induced
    resource subgraph over selected nodes. Legacy ``algorithm``, ``minimal``,
    and ``connect_with_bias`` arguments remain temporarily supported through a
    visible migration warning.

    ``loops=True`` includes resource self-loops in induced closure. The default
    skips adding them; neither option removes existing edges or enables cycles
    inside the selected simple paths.
    """
    resolved = resolve_connection_policies(
        maxlen=maxlen,
        path_policy=path_policy,
        reuse_policy=reuse_policy,
        algorithm=algorithm,
        minimal=minimal,
        connect_with_bias=connect_with_bias,
        warning_stacklevel=_warning_stacklevel,
    )

    effective_parameters(network, maxlen=resolved.maxlen,
                         path_policy=resolved.path_policy, reuse_policy=resolved.reuse_policy,
                         loops=loops)
    context = getattr(network, "_transition_context", None)
    if context and context["stack"]:
        for legacy in ("algorithm", "minimal", "connect_with_bias"):
            context["stack"][-1]["parameters"].pop(legacy, None)

    nodes = network.nodes.copy()
    working_graph = Connections(network.edges)

    def select_resource_paths(start, end):
        if resolved.path_policy == "one_shortest":
            return network._connect.bfs(
                start=start,
                end=end,
                maxlen=resolved.maxlen,
                only_signed=only_signed,
                consensus=consensus,
            )
        if resolved.path_policy == "all_shortest":
            return network._connect.bfs_all_shortest_edges(
                start=start,
                end=end,
                maxlen=resolved.maxlen,
                only_signed=only_signed,
                consensus=consensus,
            )
        return network._connect.find_paths(
            start=start,
            end=end,
            maxlen=resolved.maxlen,
            minlen=1,
            only_signed=only_signed,
            consensus=consensus,
        )

    for node1, node2 in combinations(nodes["Uniprot"], 2):
        if not network.check_node(node1) or not network.check_node(node2):
            continue

        for source, target in ((node2, node1), (node1, node2)):
            existing_path = working_graph.bfs(
                start=source,
                end=target,
                maxlen=resolved.maxlen,
                only_signed=only_signed,
                consensus=consensus,
            )
            if existing_path:
                continue

            selected_paths = select_resource_paths(source, target)
            if not selected_paths:
                continue

            reason = None
            if resolved.path_policy == "all_shortest":
                reason = {"kind": "shortest_path_union", "seed_pair": [source, target]}
            network._add_paths_to_edge_list(selected_paths, reason=reason)

            if resolved.reuse_policy == "induced_subgraph":
                connect_nodes(
                    network,
                    only_signed=only_signed,
                    consensus_only=consensus,
                    loops=loops,
                )
            if resolved.reuse_policy != "none":
                working_graph = Connections(network.edges)

    connect_nodes(
        network,
        only_signed=only_signed,
        consensus_only=consensus,
        loops=loops,
    )
    network.edges = unique_edges(network.edges)
    return
