"""Offline contracts for phosphorylation signs, identities and Boolean export."""

import json
import socket
from types import SimpleNamespace

import pandas as pd
import pytest
import requests

from neko.inputs import Universe, phosphosignor
from neko.inputs._db import phosphosignor as adapter
from neko.inputs._db import signor as signor_adapter
from neko.core.network import Network
from neko.core import tools
from neko._outputs.exports import Exports


def record(identifier='SIGNOR-1', **updates):
    result = dict(
        ENTITYA='WEE1', IDA='P30291', TYPEA='protein',
        ENTITYB='CDK1', IDB='P06493', TYPEB='protein',
        EFFECT='down-regulates activity', MECHANISM='phosphorylation',
        RESIDUE='Tyr15', SEQUENCE='GGTYG', TAX_ID='9606',
        DIRECT='t', ANNOTATOR='curator', PMID='16096060', SIGNOR_ID=identifier,
        CELL_DATA='BTO:0000007', TISSUE_DATA='', NOTES='curated evidence',
    )
    result.update(updates)
    return result


@pytest.fixture
def records():
    return pd.DataFrame([
        record(),
        record('SIGNOR-2', ENTITYA='CDC25A', IDA='P30304',
               EFFECT='up-regulates activity', MECHANISM='dephosphorylation',
               PMID='10454565'),
        record('SIGNOR-3', ENTITYA='PRKG1', IDA='Q13976', ENTITYB='CREB1',
               IDB='P16220', RESIDUE='Ser119', EFFECT='unknown'),
        record('SIGNOR-4', ENTITYA='MAPK11', IDA='Q15759', ENTITYB='CCND3',
               IDB='P30281', RESIDUE='Thr283',
               EFFECT='down-regulates quantity by destabilization'),
    ])


@pytest.fixture(autouse=True)
def offline(monkeypatch):
    def fail(*args, **kwargs):
        pytest.fail('Unexpected external request in an offline adapter test')

    monkeypatch.setattr(socket.socket, 'connect', fail)
    monkeypatch.setattr(tools.mapping, 'to_uniprot', fail)
    monkeypatch.setattr(tools.mapping, 'to_genesymbol', fail)


def signs(table):
    return {(r.source, r.target): (bool(r.is_stimulation), bool(r.is_inhibition))
            for r in table.itertuples()}


def test_activity_preserves_net_effects_and_unknowns(records):
    universe = phosphosignor(records)
    assert universe.database_name == 'PhosphoSIGNOR'
    assert signs(universe.interactions) == {
        ('P30291', 'P06493'): (False, True),
        ('P30304', 'P06493'): (True, False),
        ('Q13976', 'P16220'): (False, False),
        ('Q15759', 'P30281'): (False, True),
    }


def test_sites_separate_chemical_and_functional_signs(records):
    table = phosphosignor(records, representation='phosphosite').interactions
    assert signs(table) == {
        ('P30291', 'P06493_Y15'): (True, False),
        ('P06493_Y15', 'P06493'): (False, True),
        ('P30304', 'P06493_Y15'): (False, True),
        ('Q13976', 'P16220_S119'): (True, False),
        ('P16220_S119', 'P16220'): (False, False),
        ('Q15759', 'P30281_T283'): (True, False),
        ('P30281_T283', 'P30281'): (False, True),
    }
    assert table.attrs['node_labels']['P06493_Y15'] == 'CDK1_Y15'


def test_dephosphorylating_an_activating_site_has_negative_net_effect():
    table = phosphosignor(pd.DataFrame([record(
        MECHANISM='dephosphorylation', EFFECT='down-regulates activity',
    )]), representation='phosphosite').interactions
    assert signs(table) == {
        ('P30291', 'P06493_Y15'): (False, True),
        ('P06493_Y15', 'P06493'): (True, False),
    }


def test_effect_scope_selects_explicit_activity_records(records):
    table = phosphosignor(records, effect_scope='activity').interactions
    assert len(table) == 2
    assert {r['signor_id'] for r in table.attrs['phosphosignor']['excluded_records']} == {
        'SIGNOR-3', 'SIGNOR-4',
    }


def test_sites_preserve_histidine_and_report_collective_or_missing_residues():
    frame = pd.DataFrame([
        record('SIGNOR-H', RESIDUE='His118'),
        record('SIGNOR-SPACE', RESIDUE='Tyr 132'),
        record('SIGNOR-MULTI', RESIDUE='Ser189; Ser283'),
        record('SIGNOR-NOSITE', RESIDUE=''),
    ])
    table = phosphosignor(frame, representation='phosphosite').interactions
    assert {'P06493_H118', 'P06493_Y132'} <= set(table.target)
    excluded = table.attrs['phosphosignor']['excluded_records']
    assert {r['signor_id'] for r in excluded} == {'SIGNOR-MULTI', 'SIGNOR-NOSITE'}
    assert len(phosphosignor(frame).interactions) == 1
    assert tools.mapping_node_identifier('NME1_h118') == [None, 'NME1_H118', 'NME1_H118']


def test_conflicting_evidence_is_bimodal_and_duplicate_rows_do_not_vote():
    frame = pd.DataFrame([
        record(), record(), record('SIGNOR-OPPOSITE', EFFECT='up-regulates activity'),
    ])
    row = phosphosignor(frame).interactions.iloc[0]
    assert bool(row.is_stimulation) and bool(row.is_inhibition)
    assert not bool(row.consensus_stimulation) and not bool(row.consensus_inhibition)
    assert len(row.resource_metadata['evidence']) == 2


def test_non_phosphorylation_records_are_not_included(records):
    frame = pd.concat([records, pd.DataFrame([record('SIGNOR-BIND', MECHANISM='binding')])])
    assert len(phosphosignor(frame).interactions) == 4


def test_missing_directness_is_not_confused_with_graph_direction():
    row = phosphosignor(pd.DataFrame([record(DIRECT='')])).interactions.iloc[0]
    assert row.is_directed and not row.is_direct


@pytest.mark.parametrize('argument,value', [
    ('representation', 'process'), ('effect_scope', 'anything'),
    ('identifiers', 'anything'),
])
def test_invalid_options_fail(records, argument, value):
    with pytest.raises(ValueError, match=argument):
        phosphosignor(records, **{argument: value})


def test_rejects_compact_api_as_a_rich_source():
    with pytest.raises(ValueError, match='missing columns'):
        phosphosignor(pd.DataFrame({'entityA': ['P1'], 'entityB': ['P2']}))


def test_rejects_unknown_effect_vocabulary():
    with pytest.raises(ValueError, match='Unrecognized.*effects'):
        phosphosignor(pd.DataFrame([record(EFFECT='possibly activates')]))


def test_rejects_conflicting_records_with_one_evidence_id():
    with pytest.raises(ValueError, match='share an interaction ID'):
        phosphosignor(pd.DataFrame([record(), record(EFFECT='unknown')]))


def test_repeated_ids_preserve_site_and_context_annotations_without_extra_votes():
    frame = pd.DataFrame([
        record(), record(RESIDUE='Thr14'), record(CELL_DATA='BTO:0000008'),
        record('SIGNOR-OPPOSITE', EFFECT='up-regulates activity'),
    ])
    activity = phosphosignor(frame).interactions.iloc[0]
    assert not activity.consensus_inhibition and not activity.consensus_stimulation
    assert len(activity.resource_metadata['evidence']) == 4
    sites = phosphosignor(frame, representation='phosphosite').interactions
    assert {'P06493_Y15', 'P06493_T14'} <= set(sites.target)


def test_local_path_and_existing_signor_loader_are_equivalent(records, tmp_path, monkeypatch):
    path = tmp_path / 'signor.tsv'
    records.to_csv(path, sep='\t', index=False)
    monkeypatch.setattr(signor_adapter, '_load_signor_database', lambda: records)
    pd.testing.assert_frame_equal(phosphosignor(path).interactions,
                                  phosphosignor().interactions)


def test_empty_selection_has_a_valid_universe(records):
    table = records.assign(MECHANISM='binding')
    universe = phosphosignor(table, representation='phosphosite')
    assert len(universe) == 0
    assert {'source', 'target', 'is_stimulation'} <= set(universe.interactions)


def test_score_enrichment_never_invents_a_functional_sign(records):
    scores = pd.DataFrame({'signor_id': ['SIGNOR-3', 'SIGNOR-3'],
                           'signor-score': ['0.99', '0.99']})
    table = phosphosignor(records, scores=scores).interactions
    row = table.loc[table.source.eq('Q13976')].iloc[0]
    assert not row.is_stimulation and not row.is_inhibition
    evidence = row.resource_metadata['evidence'][0]
    assert evidence['score'] == 0.99
    assert evidence['record']['EFFECT'] == 'unknown'


@pytest.mark.parametrize('scores', [
    ['bad'], ['1.2'], ['-0.1'], ['0.1', '0.9'],
])
def test_invalid_scores_are_rejected(records, scores):
    table = pd.DataFrame({'signor_id': ['SIGNOR-3'] * len(scores),
                          'signor-score': scores})
    with pytest.raises(ValueError, match='scores'):
        phosphosignor(records, scores=table)


def test_score_download_reuses_cache_and_replaces_invalid_cache(records, tmp_path, monkeypatch):
    monkeypatch.setenv('NEKO_CACHE_DIR', str(tmp_path))
    calls = []

    def get(url, params, timeout):
        calls.append((url, params))
        return SimpleNamespace(
            content=b'signor_id\tsignor-score\nSIGNOR-3\t0.8\n',
            raise_for_status=lambda: None,
        )

    monkeypatch.setattr(adapter.requests, 'get', get)
    for _ in range(2):
        phosphosignor(records, include_scores=True)
    assert len(calls) == 1
    assert calls[0][1] == {'role': 'all', 'format': 'tsv', 'header': 'yes'}
    cache = adapter.cache_dir('phosphosignor') / 'scores.tsv'
    cache.write_text('<html>server error</html>')
    phosphosignor(records, include_scores=True)
    assert len(calls) == 2


def test_download_failure_does_not_create_score_cache(records, tmp_path, monkeypatch):
    monkeypatch.setenv('NEKO_CACHE_DIR', str(tmp_path))

    def get(*args, **kwargs):
        raise requests.ConnectionError('offline')

    monkeypatch.setattr(adapter.requests, 'get', get)
    with pytest.raises(requests.ConnectionError):
        phosphosignor(records, include_scores=True)
    assert not (adapter.cache_dir('phosphosignor') / 'scores.tsv').exists()


def test_signor_family_is_normalized_using_existing_dictionaries():
    dictionaries = {
        'complexes': pd.DataFrame(columns=['SIGNOR ID', 'LIST OF ENTITIES']),
        'protein_families': pd.DataFrame({
            'SIGNOR ID': ['SIGNOR-PF1'], 'PROT. FAMILY NAME': ['AKT'],
            'LIST OF ENTITIES': ['P31749, P31751'],
        }),
        'phenotypes': pd.DataFrame(columns=['SIGNOR ID', 'PHENOTYPE NAME']),
        'stimuli': pd.DataFrame(columns=['SIGNOR ID', 'STIMULUS NAME']),
    }
    table = phosphosignor(
        pd.DataFrame([record(IDA='SIGNOR-PF1', ENTITYA='AKT')]),
        entity_dictionaries=dictionaries,
    ).interactions
    assert table.source.tolist() == ['PROTEIN_FAMILY:AKT']
    assert table.resource_metadata.iloc[0]['evidence'][0]['record']['IDA'] == 'SIGNOR-PF1'


def test_gene_identifiers_align_with_psp_and_keep_accession_evidence(records):
    table = phosphosignor(records, representation='phosphosite',
                          identifiers='genesymbol').interactions
    assert ('WEE1', 'CDK1_Y15') in signs(table)
    assert table.attrs['node_aliases']['P06493_Y15'] == 'CDK1_Y15'
    assert table.resource_metadata.iloc[0]['evidence'][0]['record']['IDB'] == 'P06493'
    other = Universe(pd.DataFrame({
        'source': ['OTHER'], 'target': ['CDK1_Y15'], 'effect': ['activation'],
    })).interactions
    merged = Universe([table, other]).interactions
    assert 'CDK1_Y15' in set(merged.target)


def test_ambiguous_gene_alias_does_not_merge_accessions():
    frame = pd.DataFrame([
        record(), record('SIGNOR-ISOFORM', IDB='P06493-2'),
    ])
    table = phosphosignor(frame).interactions
    assert table.attrs['node_labels']['P06493'] == 'P06493'
    assert 'CDK1' not in table.attrs['node_aliases']


def test_state_network_resolves_aliases_offline_and_exports_bnet(records, tmp_path):
    universe = phosphosignor(records.iloc[:2], representation='phosphosite')
    net = Network(['WEE1', 'CDC25A', 'CDK1_phTyr15', 'CDK1'], resources=universe)
    assert set(net.nodes.Uniprot) == {'P30291', 'P30304', 'P06493_Y15', 'P06493'}
    net.connect_nodes(only_signed=True)
    assert len(net.edges) == 3
    exporter = Exports(net)
    exporter.export_bnet(tmp_path / 'sites.bnet', strict=True)
    text = (tmp_path / 'sites_1.bnet').read_text()
    assert 'CDK1_Y15, (WEE1) & !(CDC25A)' in text
    assert 'CDK1, !(CDK1_Y15)' in text
    companion = json.loads((tmp_path / 'sites_1.bnet.neko.json').read_text())
    assert companion['export']['boolean_assumptions']['inhibition_overrides_activation']
    originals = [r['Provenance']['original'] for r in companion['export']['interactions']]
    assert all(r['resource_metadata']['provider'] == 'SIGNOR' for r in originals)
    assert all(r['resource_metadata']['evidence'][0]['record']['PMID'] for r in originals)
    restored = Network.from_history(tmp_path / 'sites_1.bnet.neko.json', resources=universe)
    pd.testing.assert_frame_equal(restored.edges, net.edges)
    assert all('resource_metadata' in e.metadata['Provenance']['original']
               for e in restored.edges_as_objects())


def test_site_paths_and_alias_removal_use_resource_identities(records):
    net = Network(['WEE1', 'CDK1'], resources=phosphosignor(
        records.iloc[:2], representation='phosphosite',
    ))
    net.complete_connection(maxlen=2, only_signed=True)
    assert ('P30291', 'P06493_Y15') in set(zip(net.edges.source, net.edges.target))
    net.remove_node('P06493_phTyr15')
    assert 'P06493_Y15' not in set(net.nodes.Uniprot)


def test_connection_indexes_keep_edge_evidence_without_copying_global_aliases(records):
    universe = phosphosignor(records, representation='phosphosite')
    net = Network(['WEE1', 'CDK1'], resources=universe)
    assert net.resources.attrs['node_aliases']
    assert not net._connect.resources.attrs
    edge = net._connect.find_interactions('P30291', 'P06493_Y15').iloc[0]
    assert edge.resource_metadata['evidence'][0]['record']['SIGNOR_ID'] == 'SIGNOR-1'


def test_site_sif_roundtrip_retains_aliases_and_source_records(records, tmp_path):
    universe = phosphosignor(records.iloc[:2], representation='phosphosite')
    net = Network(['WEE1', 'CDC25A', 'CDK1_Y15', 'CDK1'], resources=universe)
    net.connect_nodes()
    Exports(net).export_sif(tmp_path / 'sites.sif')
    restored = Network(sif_file=tmp_path / 'sites.sif', resources=universe)
    assert set(restored.edges.source) == set(net.edges.source)
    assert set(restored.edges.target) == set(net.edges.target)
    assert all('resource_metadata' in row['original'] for row in restored.edges.Provenance)


def test_activity_export_and_strict_unsigned_check(records, tmp_path, capsys):
    net = Network(['WEE1', 'CDC25A', 'CDK1', 'PRKG1', 'CREB1'],
                  resources=phosphosignor(records))
    net.connect_nodes()
    exporter = Exports(net)
    with pytest.raises(ValueError, match='Strict BNet'):
        exporter.export_bnet(tmp_path / 'strict' / 'activity.bnet', strict=True)
    assert not (tmp_path / 'strict').exists()
    exporter.export_bnet(tmp_path / 'activity.bnet')
    assert 'UNDEFINED' in capsys.readouterr().out
    text = (tmp_path / 'activity_1.bnet').read_text()
    assert 'CDK1, (CDC25A) & !(WEE1)' in text
    assert 'CREB1, CREB1' in text
    assert 'CDK1_Y15' not in text
    companion = json.loads((tmp_path / 'activity_1.bnet.neko.json').read_text())
    assert companion['export']['omitted_effects'] == ['undefined']


@pytest.mark.parametrize('positive,negative', [
    (True, False), (False, True), (True, True),
])
@pytest.mark.parametrize('reverse', [False, True])
def test_evidence_merge_rejects_mixed_complex_and_regulatory_pairs(
    positive, negative, reverse,
):
    complex_edge = pd.DataFrame({
        'source': ['MEMBER'], 'target': ['COMPLEX:MEMBER_OTHER'],
        'form_complex': [True],
    })
    regulatory_edge = complex_edge.assign(
        form_complex=False, is_stimulation=positive, is_inhibition=negative,
    )
    frames = [complex_edge, regulatory_edge]
    if reverse:
        frames.reverse()
    with pytest.raises(ValueError, match='complex.*regulatory.*MEMBER'):
        Universe(frames, merge_effects=True)


@pytest.mark.parametrize('with_regulator', [False, True])
def test_evidence_merge_keeps_complex_members_mandatory_in_bnet(
    tmp_path, with_regulator,
):
    table = pd.DataFrame({
        'source': ['A', 'B', 'A'], 'target': ['C', 'C', 'C'],
        'form_complex': [True, True, True],
    })
    table.attrs['node_labels'] = {node: node for node in ['A', 'B', 'C']}
    table.attrs['node_aliases'] = table.attrs['node_labels'].copy()
    if with_regulator:
        table.loc[len(table)] = ['D', 'C', False]
        table['is_stimulation'] = table.source.eq('D')
        table.attrs['node_labels']['D'] = 'D'
        table.attrs['node_aliases']['D'] = 'D'
    net = Network(
        sorted(table.attrs['node_labels']),
        resources=Universe(table, merge_effects=True),
    )
    net.connect_nodes()
    assert net.edges.Effect.eq('form complex').sum() == 2
    Exports(net).export_bnet(tmp_path / 'complex.bnet', strict=True)
    expected = 'C, (A & B)' + (' & (D)' if with_regulator else '')
    assert expected in (tmp_path / 'complex_1.bnet').read_text().splitlines()


@pytest.mark.parametrize('merge_effects', [False, True])
@pytest.mark.parametrize('reverse', [False, True])
def test_combining_resources_keeps_site_aliases_and_reports(
    records, merge_effects, reverse,
):
    site_resource = phosphosignor(records.iloc[:1], representation='phosphosite')
    other = pd.DataFrame({
        'source': ['P06493'], 'target': ['P04637'], 'effect': ['activation'],
    })
    other.attrs['database_name'] = 'other provider'
    frames = [site_resource.interactions, other]
    if reverse:
        frames.reverse()
    combined = Universe(frames, merge_effects=merge_effects)
    net = Network(['CDK1_Y15'], resources=combined)
    assert net.nodes.Uniprot.tolist() == ['P06493_Y15']
    assert net.nodes.Genesymbol.tolist() == ['CDK1_Y15']
    assert combined.interactions.attrs['node_aliases']['CDK1_phTyr15'] == 'P06493_Y15'
    reports = combined.interactions.attrs['resource_reports']
    assert {report['database_name'] for report in reports} == {
        'PhosphoSIGNOR', 'other provider',
    }


@pytest.mark.parametrize('merge_effects', [False, True])
def test_both_merge_modes_reject_conflicting_site_aliases(records, merge_effects):
    first = phosphosignor(records.iloc[:1], representation='phosphosite').interactions
    second = first.copy()
    second.attrs['node_aliases'] = {'CDK1_Y15': 'P06493-2_Y15'}
    with pytest.raises(ValueError, match='Conflicting resource aliases'):
        Universe([first, second], merge_effects=merge_effects)


@pytest.mark.parametrize('merge_effects', [False, True])
@pytest.mark.parametrize('reverse', [False, True])
def test_alias_preservation_does_not_change_default_first_row_effects(
    records, merge_effects, reverse,
):
    first = phosphosignor(records.iloc[:1], representation='phosphosite').interactions
    other = pd.DataFrame({
        'source': ['P06493_Y15'], 'target': ['P06493'],
        'is_stimulation': [True], 'is_inhibition': [False],
    })
    frames = [first, other]
    if reverse:
        frames.reverse()
    combined = Universe(frames, merge_effects=merge_effects)
    net = Network(['CDK1_Y15', 'CDK1'], resources=combined)
    net.connect_nodes()
    expected = (
        'bimodal' if merge_effects
        else 'stimulation' if reverse else 'inhibition'
    )
    assert net.edges.Effect.tolist() == [expected]
    assert len(combined.interactions) == (2 if merge_effects else 3)


@pytest.mark.parametrize('merge_effects', [False, True])
@pytest.mark.parametrize('protein', ['P04637', 'TP53'])
def test_subgroup_resolves_site_alias_among_other_provider_proteins(
    records, monkeypatch, merge_effects, protein,
):
    looked_up = []

    def to_uniprot(identifier):
        looked_up.append(identifier)
        return {'TP53': 'P04637', 'P04637': 'P04637'}.get(identifier)

    def to_genesymbol(identifier):
        looked_up.append(identifier)
        return {'P04637': 'TP53'}.get(identifier, identifier)

    monkeypatch.setattr(tools.mapping, 'to_uniprot', to_uniprot)
    monkeypatch.setattr(tools.mapping, 'to_genesymbol', to_genesymbol)
    sites = phosphosignor(records.iloc[:1], representation='phosphosite')
    other = pd.DataFrame({
        'source': ['P06493'], 'target': ['P04637'], 'effect': ['activation'],
    })
    combined = Universe([sites.interactions, other], merge_effects=merge_effects)
    net = Network(['CDK1_phTyr15', protein], resources=combined)
    net.connect_subgroup(iter(['CDK1_phTyr15', protein]), maxlen=2)
    assert set(zip(net.edges.source, net.edges.target)) == {
        ('P06493_Y15', 'P06493'), ('P06493', 'P04637'),
    }
    assert net.check_gene_list_format(
        ['CDK1_phTyr15', protein],
    ) == tools.check_gene_list_format([protein])
    net.remove_path(['CDK1_phTyr15', 'P06493', protein])
    assert net.edges.empty
    assert 'CDK1_phTyr15' not in looked_up
