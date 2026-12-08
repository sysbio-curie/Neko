"""Offline regression checks for self-loops and directed reciprocal edges."""

import socket

import pandas as pd
import pytest

import neko.core.network as network_module
from neko.core.network import Network
from neko.inputs import identifier_mapping


@pytest.fixture
def make_network(monkeypatch):
    def no_network(*args, **kwargs):
        raise AssertionError('Self-interaction tests must remain offline.')

    monkeypatch.setattr(socket, 'getaddrinfo', no_network)
    monkeypatch.setattr(identifier_mapping, 'to_uniprot', lambda node: node)
    monkeypatch.setattr(identifier_mapping, 'to_genesymbol', lambda node: node)
    monkeypatch.setattr(
        network_module, 'mapping_node_identifier',
        lambda node: [None, node, node],
    )

    def make(nodes=('A', 'B'), pairs=(('A', 'A'), ('A', 'B'), ('B', 'A'))):
        resources = pd.DataFrame([
            {'source': source, 'target': target, 'is_directed': True,
             'is_stimulation': True, 'is_inhibition': False,
             'form_complex': False, 'references': 'PMID:1'}
            for source, target in pairs
        ])
        return Network(initial_nodes=list(nodes), resources=resources)

    return make


def edge_pairs(network):
    return set(network.edges[['source', 'target']].itertuples(
        index=False, name=None,
    ))


@pytest.mark.parametrize('nodes', [('A',), ('A', 'B')])
@pytest.mark.parametrize('loops', [None, False, True])
def test_connect_nodes_includes_self_loops_and_preserves_direction(make_network, nodes, loops):
    network = make_network(nodes)
    options = {} if loops is None else {'loops': loops}
    network.connect_nodes(**options)
    network.connect_nodes(**options)  # Repeated closure must not duplicate edges.
    expected = {('A', 'A')} if loops else set()
    if len(nodes) > 1:
        expected.update({('A', 'B'), ('B', 'A')})
    assert edge_pairs(network) == expected
    assert len(network.edges) == len(network.edges_as_objects()) == len(expected)


@pytest.mark.parametrize('only_signed,consensus,expected', [
    (False, False, {('A', 'A')}),
    (True, False, {('A', 'A')}),
    (True, True, set()),
])
def test_self_loops_obey_sign_filters(make_network, only_signed, consensus, expected):
    network = make_network(nodes=('A',))
    network.connect_nodes(only_signed=only_signed, consensus_only=consensus, loops=True)
    assert edge_pairs(network) == expected


@pytest.mark.parametrize('policy', ['one_shortest', 'all_shortest', 'all_bounded'])
@pytest.mark.parametrize('loops', [None, False, True])
@pytest.mark.parametrize('reuse', ['none', 'discovered_paths', 'induced_subgraph'])
def test_complete_connection_includes_self_loop(make_network, policy, loops, reuse):
    network = make_network()
    options = {} if loops is None else {'loops': loops}
    network.complete_connection(path_policy=policy, reuse_policy=reuse, **options)
    expected = {('A', 'B'), ('B', 'A')}
    if loops:
        expected.add(('A', 'A'))
    assert edge_pairs(network) == expected


def test_loop_option_does_not_remove_existing_edges(make_network):
    network = make_network()
    network.connect_nodes(loops=True)
    network.connect_nodes(loops=False)
    network.complete_connection(loops=False)
    assert ('A', 'A') in edge_pairs(network)


@pytest.mark.parametrize('loops', [False, True])
@pytest.mark.parametrize('strategy', ['radial', 'complete'])
def test_atopo_respects_loop_option_without_outputs(make_network, loops, strategy):
    network = make_network()
    network.connect_as_atopo(strategy=strategy, loops=loops)
    expected = {('A', 'B'), ('B', 'A')}
    if loops:
        expected.add(('A', 'A'))
    assert edge_pairs(network) == expected


@pytest.mark.parametrize('loops', [False, True])
def test_atopo_keeps_other_interactions_of_self_regulating_node(make_network, loops):
    network = make_network(
        nodes=('A',), pairs=(('A', 'C'), ('C', 'B'), ('C', 'C')),
    )
    network.connect_as_atopo(outputs=['B'], loops=loops)
    expected = {('A', 'C'), ('C', 'B')}
    if loops:
        expected.add(('C', 'C'))
    assert 'C' in set(network.nodes.Uniprot)
    assert edge_pairs(network) == expected
    assert len(network.edges_as_objects()) == len(expected)


@pytest.mark.parametrize('loops', [False, True])
@pytest.mark.parametrize('strategy', [None, 'radial', 'complete'])
def test_atopo_loop_cleanup_preserves_symbol_backed_identifiers(
        make_network, monkeypatch, loops, strategy):
    aliases = {'EGFR': 'P00533', 'KRAS': 'P01116'}
    monkeypatch.setattr(identifier_mapping, 'to_uniprot', lambda node: aliases.get(node, node))
    monkeypatch.setattr(
        network_module, 'mapping_node_identifier',
        lambda node: [None, node, aliases.get(node, node)],
    )
    network = make_network(
        nodes=('EGFR', 'KRAS'),
        pairs=(('EGFR', 'EGFR'), ('EGFR', 'KRAS'), ('KRAS', 'EGFR')),
    )
    network.connect_nodes(loops=True)
    assert set(network.nodes.Uniprot) == {'EGFR', 'KRAS'}
    network.connect_as_atopo(strategy=strategy, loops=loops)
    expected = {('EGFR', 'KRAS'), ('KRAS', 'EGFR')}
    if loops:
        expected.add(('EGFR', 'EGFR'))
    assert edge_pairs(network) == expected
    assert {(edge.source, edge.target) for edge in network.edges_as_objects()} == expected
    assert edge_pairs(network._states[network.current_state_id]) == expected
