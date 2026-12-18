import pandas as pd
import pytest

from neko.core import tools
from neko.core.network import Network
from neko.inputs._db.psp import psp
from neko.inputs import Universe, phosphosite, phosphosignor
from neko._outputs.exports import Exports


def phosphosite_frames():
    kinase_substrate = pd.DataFrame({
        'KIN_ORGANISM': ['human', 'human'],
        'SUB_ORGANISM': ['human', 'human'],
        'GENE': ['K1', 'S1'],
        'SUB_GENE': ['S1', 'S2'],
        'SUB_MOD_RSD': ['S9', 'T10'],
    })
    regulatory_sites = pd.DataFrame({
        'ORGANISM': ['human', 'human'],
        'GENE': ['S1', 'S2'],
        'MOD_RSD': ['S9-p', 'T10-p'],
        'ON_FUNCTION': ['activity induced', 'activity induced'],
    })

    return kinase_substrate, regulatory_sites


def test_inhibitory_site_does_not_make_its_kinase_a_site_inhibitor():
    ks, rs = phosphosite_frames()
    rs.loc[0, 'ON_FUNCTION'] = 'enzymatic activity, inhibited'
    table = psp('human', ks, rs).set_index(['source', 'target'])
    kinase = table.loc[('K1', 'S1_S9')]
    consequence = table.loc[('S1_S9', 'S1')]
    assert kinase.is_stimulation and not kinase.is_inhibition
    assert consequence.is_inhibition and not consequence.is_stimulation


def test_unknown_site_effect_keeps_the_known_phosphorylation_event():
    ks, rs = phosphosite_frames()
    rs = rs.iloc[1:]
    table = psp('human', ks, rs).set_index(['source', 'target'])
    assert table.loc[('K1', 'S1_S9')].is_stimulation
    consequence = table.loc[('S1_S9', 'S1')]
    assert not consequence.is_stimulation and not consequence.is_inhibition


def test_conflicting_regulatory_annotations_are_preserved_in_any_order():
    ks, rs = phosphosite_frames()
    rs = pd.concat([rs, rs.iloc[[0]].assign(ON_FUNCTION='activity inhibited')])
    for annotations in [rs, rs.iloc[::-1]]:
        table = psp('human', ks, annotations).set_index(['source', 'target'])
        site = table.loc[('S1_S9', 'S1')]
        kinase = table.loc[('K1', 'S1_S9')]
        assert site.is_stimulation and site.is_inhibition
        assert kinase.is_stimulation and not kinase.is_inhibition


def test_loading_does_not_modify_supplied_frames():
    ks, rs = phosphosite_frames()
    expected_ks, expected_rs = ks.copy(deep=True), rs.copy(deep=True)
    psp('human', ks, rs)
    pd.testing.assert_frame_equal(ks, expected_ks)
    pd.testing.assert_frame_equal(rs, expected_rs)


def signor_site(effect):
    return pd.DataFrame([dict(
        ENTITYA='K1', IDA='UP_K1', ENTITYB='S1', IDB='UP_S1',
        MECHANISM='phosphorylation', EFFECT=effect, RESIDUE='Ser9',
        DIRECT='t', ANNOTATOR='curator', PMID='123456', SIGNOR_ID='SIGNOR-1',
    )])


def test_signor_can_supply_a_functional_effect_missing_from_psp():
    ks, rs = phosphosite_frames()
    psp_resource = phosphosite(kinase_substrate=ks, regulatory_sites=rs.iloc[1:])
    signor_resource = phosphosignor(
        signor_site('down-regulates activity'),
        representation='phosphosite', identifiers='genesymbol',
    )
    for frames in [[psp_resource.interactions, signor_resource.interactions],
                   [signor_resource.interactions, psp_resource.interactions]]:
        combined = Universe(frames, merge_effects=True, name='PSP + PhosphoSIGNOR')
        row = combined.interactions.set_index(['source', 'target']).loc[('S1_S9', 'S1')]
        assert row.is_inhibition and not row.is_stimulation
        assert set(row.resource_metadata['providers']) == {'SIGNOR', 'PhosphoSitePlus'}
        net = Network(['K1', 'S1_S9', 'S1'], resources=combined)
        net.connect_nodes(only_signed=True)
        assert net.edges.set_index(['source', 'target']).loc[('K1', 'S1_S9')].Effect == 'stimulation'
        assert net.edges.set_index(['source', 'target']).loc[('S1_S9', 'S1')].Effect == 'inhibition'


def test_cross_source_conflicts_stay_bimodal_and_keep_both_providers(tmp_path):
    ks, rs = phosphosite_frames()
    psp_table = psp('human', ks, rs)
    signor_table = phosphosignor(
        signor_site('down-regulates activity'),
        representation='phosphosite', identifiers='genesymbol',
    ).interactions
    for frames in [[psp_table, signor_table], [signor_table, psp_table]]:
        combined = Universe(frames, merge_effects=True, name='PSP + PhosphoSIGNOR')
        row = combined.interactions.set_index(['source', 'target']).loc[('S1_S9', 'S1')]
        assert row.is_stimulation and row.is_inhibition
        assert not row.consensus_stimulation and not row.consensus_inhibition
        net = Network(['K1', 'S1_S9', 'S1'], resources=combined)
        net.connect_nodes()
        exporter = Exports(net)
        exporter.export_bnet(tmp_path / 'combined.bnet', n=2, strict=True)
        assert 'S1, (S1_S9)' in (tmp_path / 'combined_1.bnet').read_text()
        assert 'S1, !(S1_S9)' in (tmp_path / 'combined_2.bnet').read_text()
        evidence = net.edges.set_index(['source', 'target']).loc[('S1_S9', 'S1')].Provenance
        assert set(evidence['original']['resource_metadata']['providers']) == {
            'SIGNOR', 'PhosphoSitePlus',
        }


def test_combination_rejects_mismatched_endpoint_names():
    ks, rs = phosphosite_frames()
    with pytest.raises(ValueError, match='align endpoint naming'):
        Universe([
            psp('human', ks, rs),
            phosphosignor(signor_site('down-regulates activity'),
                          representation='phosphosite').interactions,
        ], merge_effects=True)


def test_psp_unknown_effect_can_be_explicitly_filtered_for_boolean_export(tmp_path):
    ks, rs = phosphosite_frames()
    resources = psp('human', ks, rs.iloc[1:])
    net = Network(['K1', 'S1_S9', 'S1'], resources=resources)
    net.connect_nodes()
    with pytest.raises(ValueError, match='Strict BNet'):
        Exports(net).export_bnet(tmp_path / 'unknown.bnet', strict=True)
    signed = Network(['K1', 'S1_S9', 'S1'], resources=resources)
    signed.connect_nodes(only_signed=True)
    assert len(signed.edges) == 1
    Exports(signed).export_bnet(tmp_path / 'known.bnet', strict=True)


@pytest.mark.parametrize('annotation,positive,negative', [
    ('enzymatic activity, induced', True, False),
    ('ACTIVITY, INHIBITED', False, True),
    ('activity induced; activity inhibited', True, True),
    ('protein degradation', False, False),
    ('', False, False),
])
def test_psp_activity_annotations_only_describe_the_site_consequence(
    annotation, positive, negative,
):
    ks, rs = phosphosite_frames()
    rs.loc[0, 'ON_FUNCTION'] = annotation
    table = psp('human', ks, rs).set_index(['source', 'target'])
    site = table.loc[('S1_S9', 'S1')]
    assert bool(site.is_stimulation) == positive
    assert bool(site.is_inhibition) == negative
    assert table.loc[('K1', 'S1_S9')].is_stimulation


def test_psp_keeps_original_accessions_experiment_flags_and_explicit_references():
    ks, rs = phosphosite_frames()
    ks = ks.assign(KIN_ACC_ID='Q00001', SUB_ACC_ID='P00001-2',
                   IN_VIVO_RXN='X', IN_VITRO_RXN='', PMID='12345')
    rs = rs.assign(PMID='67890')
    table = psp('human', ks, rs).set_index(['source', 'target'])
    kinase = table.loc[('K1', 'S1_S9')]
    site = table.loc[('S1_S9', 'S1')]
    assert kinase.references == '12345'
    assert site.references == '67890'
    evidence = kinase.resource_metadata['evidence'][0]['record']
    assert evidence['SUB_ACC_ID'] == 'P00001-2'
    assert evidence['IN_VIVO_RXN'] == 'X'


def test_empty_psp_input_returns_a_valid_empty_resource():
    ks, rs = phosphosite_frames()
    assert psp('human', ks.iloc[:0], rs).empty


def test_phosphosite_identifier_bypasses_uniprot(monkeypatch):
    monkeypatch.setattr(
        tools.mapping,
        'to_uniprot',
        lambda value: (_ for _ in ()).throw(
            AssertionError('phosphosites must not reach UniProt'),
        ),
    )

    assert tools.mapping_node_identifier('MAP3K4_T1494') == [
        None,
        'MAP3K4_T1494',
        'MAP3K4_T1494',
    ]
    assert tools.mapping_node_identifier('MAP3K4_t1494') == [
        None,
        'MAP3K4_T1494',
        'MAP3K4_T1494',
    ]
    assert tools.mapping_node_identifier('GENE_PART_s42') == [
        None,
        'GENE_PART_S42',
        'GENE_PART_S42',
    ]
    assert tools.check_gene_list_format(['MAP3K4_T1494']) is True


def test_phosphosite_network_uses_resource_identifiers(monkeypatch):
    kinase_substrate, regulatory_sites = phosphosite_frames()
    resources = psp(
        'human',
        kinase_substrate=kinase_substrate,
        regulatory_sites=regulatory_sites,
    )
    calls = []

    def to_uniprot(value):
        calls.append(value)
        return {'K1': 'UP_K1', 'S1': 'UP_S1', 'S2': 'UP_S2'}.get(value)

    monkeypatch.setattr(tools.mapping, 'to_uniprot', to_uniprot)
    monkeypatch.setattr(
        tools.mapping,
        'to_genesymbol',
        lambda value: {
            'UP_K1': 'K1',
            'UP_S1': 'S1',
            'UP_S2': 'S2',
        }.get(value, value),
    )
    network = Network(
        initial_nodes=['S1_S9', 'S2_T10'],
        resources=resources,
    )

    network.complete_connection(
        maxlen=2,
        path_policy='one_shortest',
        reuse_policy='induced_subgraph',
        only_signed=True,
    )

    assert set(network.nodes['Uniprot']) >= {'S1_S9', 'S1', 'S2_T10'}
    assert {
        ('S1_S9', 'S1'),
        ('S1', 'S2_T10'),
    } <= set(network.edges[['source', 'target']].itertuples(
        index=False,
        name=None,
    ))
    assert 'S1_S9' not in calls
    assert 'S2_T10' not in calls
