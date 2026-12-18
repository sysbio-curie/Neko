"""Build phosphorylation-state edges from PhosphoSitePlus evidence."""

from pathlib import Path
import re
from typing import Literal

import pandas as pd

from ... import data as _data
from ._misc import aggregate_interactions


def _activity_flags(value):
    """Interpret activity consequences without changing modification signs."""
    positive = negative = False
    if isinstance(value, str):
        for annotation in value.casefold().split(';'):
            if 'activity' in annotation:
                positive |= bool(re.search(r'\binduced\b', annotation))
                negative |= bool(re.search(r'\binhibited\b', annotation))
    return positive, negative


def _references(record):
    # Counts of literature experiments are not PubMed identifiers.
    return next((record[key] for key in ('PMID', 'PMIDs', 'PMIDS', 'PUBMED_ID')
                 if record.get(key)), None)


def psp(
    organism: Literal['human', 'mouse', 'rat'],
    kinase_substrate: str | Path | pd.DataFrame | None = None,
    regulatory_sites: str | Path | pd.DataFrame | None = None,
) -> pd.DataFrame:
    """Load PSP using NeKo's automatic providers or supplied TSVs/DataFrames.

    Kinase-to-phosphorylated-site edges are positive independently of the
    substrate's activity consequence. Regulatory-site activity annotations
    determine only site-to-protein signs. Missing consequences remain unsigned
    and conflicting annotations remain bimodal. ``Network`` can explicitly
    select signed edges with ``only_signed=True`` when required.

    Endpoints retain PSP's gene/site naming. Original records, including any
    accession/isoform and experimental evidence fields, are kept in
    ``resource_metadata``. No cross-source residue renumbering is performed.
    """
    if organism not in {'human', 'mouse', 'rat'}:
        raise ValueError('organism must be human, mouse or rat.')

    def load(value, dataset, required):
        if value is None:
            value = getattr(_data, f'phosphosite_{dataset}')()
        elif isinstance(value, (str, Path)):
            value = pd.read_table(value)
        if not isinstance(value, pd.DataFrame):
            raise ValueError(f"Invalid type for '{dataset}' ({type(value)}).")
        missing = required - set(value)
        if missing:
            raise ValueError(f'PSP {dataset} is missing columns: {sorted(missing)}.')
        return value.copy().fillna('')

    ks = load(kinase_substrate, 'kinase_substrate', {
        'KIN_ORGANISM', 'SUB_ORGANISM', 'GENE', 'SUB_GENE', 'SUB_MOD_RSD',
    })
    rs = load(regulatory_sites, 'regulatory_sites', {
        'ORGANISM', 'GENE', 'MOD_RSD', 'ON_FUNCTION',
    })
    ks = ks.loc[ks['KIN_ORGANISM'].eq(organism) & ks['SUB_ORGANISM'].eq(organism)]
    rs = rs.loc[rs['ORGANISM'].eq(organism)]
    effects = {}
    for record in rs.to_dict('records'):
        residue = str(record['MOD_RSD']).strip()
        if not residue.endswith('-p'):
            continue
        residue = residue[:-2].upper()
        site = str(record['GENE']).strip() + '_' + residue
        if record not in effects.setdefault(site, []):
            effects[site].append(record)

    rows, sites, excluded = [], {}, []

    def edge(source, target, positive, negative, role, dataset, record):
        rows.append({
            'source': source, 'target': target, 'is_directed': True,
            'is_stimulation': positive, 'is_inhibition': negative,
            'form_complex': False,
            'type': 'phosphorylation' if role == 'modification' else 'site_effect',
            'references': _references(record) if record else None,
            'sources': 'PhosphoSitePlus',
            'resource_metadata': {
                'provider': 'PhosphoSitePlus', 'representation': 'phosphosite',
                'dataset': dataset, 'edge_role': role, 'record': record,
                'annotation_status': 'reported' if record else 'not_available',
            },
        })

    for record in ks.to_dict('records'):
        kinase = str(record['GENE']).strip()
        substrate = str(record['SUB_GENE']).strip()
        residue = str(record['SUB_MOD_RSD']).strip().upper()
        if not kinase or not substrate or not re.fullmatch(r'[STYH][1-9]\d*', residue):
            excluded.append({'reason': 'missing_or_unsupported_endpoint_or_site',
                             'record': record})
            continue
        site = substrate + '_' + residue
        sites[site] = substrate
        edge(kinase, site, True, False, 'modification', 'kinase_substrate', record)

    for site, substrate in sites.items():
        annotations = effects.get(site, [])
        if not annotations:
            edge(site, substrate, False, False, 'site_effect', 'regulatory_sites', None)
        for record in annotations:
            positive, negative = _activity_flags(record['ON_FUNCTION'])
            edge(site, substrate, positive, negative, 'site_effect', 'regulatory_sites', record)

    table = aggregate_interactions(pd.DataFrame(rows, columns=[
        'source', 'target', 'is_directed', 'is_stimulation', 'is_inhibition',
        'form_complex', 'type', 'references', 'sources', 'resource_metadata',
    ]))
    nodes = set(table.source) | set(table.target)
    table.attrs.update(
        database_name='phosphosite',
        node_labels={node: node for node in nodes},
        node_aliases={node: node for node in nodes},
        phosphosite={'organism': organism, 'excluded_records': excluded},
    )
    return table
