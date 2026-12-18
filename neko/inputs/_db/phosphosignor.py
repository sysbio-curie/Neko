"""Site-resolved and protein-level views of SIGNOR phosphorylation evidence.

The compact PhosphoSIGNOR API assigns signs even to records whose original
functional effect is unknown. Build signs from the rich SIGNOR release instead;
the API is used only for optional score enrichment.
"""

from io import BytesIO
from pathlib import Path
from typing import Literal, Mapping
import logging
import re

import pandas as pd
import requests

from neko._cache import cache_dir
from . import signor as _signor

logger = logging.getLogger(__name__)

PHOSPHOSIGNOR_URL = (
    'https://signor.uniroma2.it/PhosphoSIGNOR/apis/v1/index.php'
)
_REQUIRED_COLUMNS = _signor.SIGNOR_REQUIRED_COLUMNS | {
    'ENTITYA', 'ENTITYB', 'MECHANISM', 'RESIDUE',
}
_MECHANISMS = {'phosphorylation', 'dephosphorylation'}
_EFFECTS = {
    'unknown': 0,
    '': 0,
    'up-regulates': 1,
    'down-regulates': -1,
    'up-regulates activity': 1,
    'down-regulates activity': -1,
    'up-regulates quantity': 1,
    'down-regulates quantity': -1,
    'up-regulates quantity by stabilization': 1,
    'down-regulates quantity by destabilization': -1,
    'up-regulates quantity by expression': 1,
    'down-regulates quantity by repression': -1,
}
_RESIDUE = re.compile(r'^(Ser|Thr|Tyr|His|[STYH])\s*([1-9]\d*)$', re.I)
_AMINO_ACIDS = {'ser': 'S', 'thr': 'T', 'tyr': 'Y', 'his': 'H'}


def _read_table(value) -> pd.DataFrame:
    if isinstance(value, pd.DataFrame):
        return value.copy().fillna('')
    return pd.read_csv(value, sep='\t', dtype=str, keep_default_na=False)


def _score_table(df: pd.DataFrame) -> pd.DataFrame:
    required = {'signor_id', 'signor-score'}
    if not required <= set(df):
        raise ValueError('PhosphoSIGNOR scores require signor_id and signor-score.')
    scores = pd.to_numeric(df['signor-score'], errors='coerce')
    if df.empty or scores.isna().any() or not scores.between(0, 1).all():
        raise ValueError('PhosphoSIGNOR returned empty or invalid scores.')
    result = df[['signor_id']].assign(score=scores)
    if result['signor_id'].isna().any() or result['signor_id'].eq('').any():
        raise ValueError('PhosphoSIGNOR returned an empty interaction ID.')
    if result.groupby('signor_id')['score'].nunique().gt(1).any():
        raise ValueError('PhosphoSIGNOR returned conflicting scores for one ID.')
    return result.drop_duplicates('signor_id')


def download_phosphosignor_scores(timeout: float = 30.0) -> pd.DataFrame:
    """Read validated scores from the managed cache or the bulk PTM API."""
    path = cache_dir('phosphosignor') / 'scores.tsv'
    if path.exists():
        try:
            return _score_table(_read_table(path))
        except (OSError, ValueError) as error:
            logger.warning('Ignoring invalid PhosphoSIGNOR score cache: %s', error)
    response = requests.get(
        PHOSPHOSIGNOR_URL,
        params={'role': 'all', 'format': 'tsv', 'header': 'yes'},
        timeout=timeout,
    )
    response.raise_for_status()
    table = _read_table(BytesIO(response.content))
    scores = _score_table(table)
    _signor._cache_dataframe(table, path, '\t')
    return scores


def _site_suffix(value: str) -> str | None:
    match = _RESIDUE.fullmatch(value.strip())
    if not match:
        return None
    residue, position = match.groups()
    return _AMINO_ACIDS.get(residue.lower(), residue.upper()) + position


def _effect_type(value: str) -> str:
    if 'activity' in value:
        return 'activity'
    if 'quantity' in value:
        return 'quantity'
    return 'unknown' if not _EFFECTS[value] else 'unspecified'


def phosphosignor(
    path: str | Path | pd.DataFrame | None = None,
    *,
    representation: Literal['activity', 'phosphosite'] = 'activity',
    effect_scope: Literal['all', 'activity'] = 'all',
    identifiers: Literal['uniprot', 'genesymbol'] = 'uniprot',
    entity_dictionaries: Mapping[str, pd.DataFrame] | None = None,
    normalize_entities: bool = True,
    include_scores: bool = False,
    scores: str | Path | pd.DataFrame | None = None,
) -> pd.DataFrame:
    """Build a NeKo interaction table from the rich SIGNOR release.

    ``path`` accepts a SIGNOR TSV or DataFrame, not the compact PTM export.
    Without it, reuse the existing validated SIGNOR cache/download machinery.
    ``activity`` keeps protein-to-protein functional effects; ``phosphosite``
    represents phosphorylated sites explicitly. Unknown effects remain unsigned.
    ``effect_scope='activity'`` selects only explicitly activity-qualified
    records; the default retains quantity and unspecified effects as well.

    Canonical endpoints use UniProt accessions by default, with gene/site
    aliases and display labels carried in DataFrame attributes. Choose
    ``identifiers='genesymbol'`` to align endpoints with PhosphoSitePlus.
    ``scores`` accepts a local PhosphoSIGNOR bulk table. ``include_scores=True``
    downloads scores only if no local table was supplied. Scores never set signs.

    The ``phosphosignor`` attribute reports exclusions. Missing, unsupported or
    collective residue annotations cannot create an individual site node and
    are excluded only from the phosphosite view, without splitting evidence.
    """
    for name, value, choices in (
        ('representation', representation, {'activity', 'phosphosite'}),
        ('effect_scope', effect_scope, {'all', 'activity'}),
        ('identifiers', identifiers, {'uniprot', 'genesymbol'}),
    ):
        if value not in choices:
            raise ValueError(f'{name} must be one of {sorted(choices)}.')

    raw = _signor._load_signor_database() if path is None else _read_table(path)
    missing = _REQUIRED_COLUMNS - set(raw)
    if missing:
        raise ValueError(f'SIGNOR phosphorylation table is missing columns: {sorted(missing)}.')
    raw = raw.copy().fillna('').reset_index(drop=True)
    for column in _REQUIRED_COLUMNS:
        raw[column] = raw[column].astype(str).str.strip()
    raw['MECHANISM'] = raw['MECHANISM'].str.casefold()
    raw['EFFECT'] = raw['EFFECT'].str.casefold()
    selected = raw.loc[raw['MECHANISM'].isin(_MECHANISMS)].copy()
    if selected[['IDA', 'IDB', 'SIGNOR_ID']].eq('').any().any():
        raise ValueError('SIGNOR phosphorylation records require endpoint and interaction IDs.')
    invalid = set(selected['EFFECT']) - set(_EFFECTS)
    if invalid:
        raise ValueError(f'Unrecognized SIGNOR phosphorylation effects: {sorted(invalid)}.')
    # The original interaction ID identifies evidence shared with ordinary
    # SIGNOR. Exact repeated input rows must not become extra consensus votes.
    selected = selected.drop_duplicates()
    stable_fields = ['IDA', 'IDB', 'MECHANISM', 'EFFECT', 'PMID']
    conflicting_ids = selected.groupby('SIGNOR_ID')[stable_fields].nunique()
    if conflicting_ids.gt(1).any().any():
        raise ValueError('Conflicting SIGNOR records share an interaction ID.')
    selected['_is_direct'] = _signor._parse_signor_directness(
        selected['DIRECT'].replace('', pd.NA),
    )
    excluded = []
    if effect_scope == 'activity':
        keep = selected['EFFECT'].isin({
            'up-regulates activity', 'down-regulates activity',
        })
        excluded.extend({'signor_id': r.SIGNOR_ID, 'reason': 'effect_scope'}
                        for r in selected.loc[~keep].itertuples())
        selected = selected.loc[keep].copy()

    normalized = selected.copy()
    has_groups = any(selected[column].str.startswith('SIGNOR-').any()
                     for column in ('IDA', 'IDB'))
    if normalize_entities and has_groups:
        dictionaries = (entity_dictionaries if entity_dictionaries is not None
                        else _signor._load_signor_entity_dictionaries())
        normalized = _signor.normalize_signor_entities(selected, dictionaries)

    score_map = {}
    if scores is not None or include_scores:
        score_df = (_score_table(_read_table(scores)) if scores is not None
                    else download_phosphosignor_scores())
        score_map = score_df.set_index('signor_id')['score'].to_dict()

    labels, aliases, rows = {}, {}, []

    def endpoint(identifier, label, *other_aliases):
        label = label or identifier
        # Keep existing typed SIGNOR group identities intact.
        if ':' in identifier or identifier.startswith('SIGNOR-'):
            label = identifier
        labels.setdefault(identifier, label)
        for alias in (identifier, label, *other_aliases):
            if alias:
                aliases.setdefault(alias, set()).add(identifier)
        return identifier

    for index, record in selected.iterrows():
        norm = normalized.loc[index]
        source = endpoint(norm['IDA'], record['ENTITYA'], record['IDA'])
        target = endpoint(norm['IDB'], record['ENTITYB'], record['IDB'])
        mechanism = record['MECHANISM']
        sign = _EFFECTS[record['EFFECT']]
        metadata = {
            'provider': 'SIGNOR',
            'representation': representation,
            'effect_type': _effect_type(record['EFFECT']),
            'record': record.drop(labels=['_is_direct']).to_dict(),
            'score': score_map.get(record['SIGNOR_ID']),
        }
        direct = bool(record['_is_direct'])

        def edge(a, b, edge_sign, role):
            rows.append({
                'source': a, 'target': b,
                'is_directed': True, 'is_direct': direct,
                'is_stimulation': edge_sign == 1,
                'is_inhibition': edge_sign == -1, 'form_complex': False,
                'consensus_direction': True,
                'curation_effort': record['ANNOTATOR'],
                'references': record['PMID'], 'sources': record['SIGNOR_ID'],
                'resource_metadata': {**metadata, 'edge_role': role},
                'type': mechanism if role != 'site_effect' else 'site_effect',
            })

        if representation == 'activity':
            edge(source, target, sign, 'protein_effect')
            continue
        suffix = _site_suffix(record['RESIDUE'])
        if suffix is None:
            excluded.append({
                'signor_id': record['SIGNOR_ID'],
                'reason': 'missing_residue' if not record['RESIDUE'] else 'unsupported_or_collective_residue',
                'residue': record['RESIDUE'],
            })
            continue
        site = endpoint(
            target + '_' + suffix, labels[target] + '_' + suffix,
            record['IDB'] + '_ph' + record['RESIDUE'],
            record['ENTITYB'] + '_ph' + record['RESIDUE'],
        )
        modification_sign = 1 if mechanism == 'phosphorylation' else -1
        edge(source, site, modification_sign, 'modification')
        # Net enzyme effect = modification sign * phosphorylated-site effect.
        edge(site, target, sign * modification_sign, 'site_effect')

    base_columns = [
        'source', 'target', 'is_directed', 'is_direct', 'is_stimulation',
        'is_inhibition', 'form_complex', 'consensus_direction',
        'curation_effort', 'references', 'sources', 'resource_metadata', 'type',
    ]
    table = pd.DataFrame(rows, columns=base_columns)
    # Reuse SIGNOR's existing sign/consensus aggregation, retaining the full
    # record list for each pair rather than discarding qualifiers or conflicts.
    votes = table.drop_duplicates(['source', 'target', 'sources'])
    result = _signor._group_by_source_target(votes)
    if not table.empty:
        groups = table.groupby(['source', 'target'], sort=False, dropna=False)
        result['resource_metadata'] = [
            {'provider': 'SIGNOR', 'representation': representation,
             'evidence': group['resource_metadata'].tolist()}
            for _, group in groups
        ]
        result['type'] = ['; '.join(dict.fromkeys(group['type']))
                          for _, group in groups]

    # Ambiguous display labels must not collapse different accessions. Their
    # canonical IDs remain usable, and ambiguous aliases are not installed.
    label_counts = pd.Series(list(labels.values()), dtype=str).value_counts()
    labels = {key: (value if label_counts[value] == 1 else key)
              for key, value in labels.items()}
    if identifiers == 'genesymbol':
        result['source'] = result['source'].map(labels)
        result['target'] = result['target'].map(labels)
    installed_aliases = {
        alias: (labels[next(iter(ids))] if identifiers == 'genesymbol' else next(iter(ids)))
        for alias, ids in aliases.items() if len(ids) == 1
    }
    used = set(result['source']) | set(result['target'])
    result.attrs.update(
        database_name='PhosphoSIGNOR',
        node_labels={
            (labels[key] if identifiers == 'genesymbol' else key): value
            for key, value in labels.items()
            if (labels[key] if identifiers == 'genesymbol' else key) in used
        },
        node_aliases={key: value for key, value in installed_aliases.items() if value in used},
        phosphosignor={
            'representation': representation, 'effect_scope': effect_scope,
            'identifiers': identifiers, 'selected_records': len(selected),
            'selected_interactions': selected['SIGNOR_ID'].nunique(),
            'excluded_records': excluded,
            'source': _signor.SIGNOR_URL if path is None else 'local SIGNOR table',
        },
    )
    return result
