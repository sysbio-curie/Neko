"""Render offline before/after networks from repository test fixtures.

Run with the project's dependencies and Graphviz installed::

    python scripts/compare_self_loops.py

Baseline strategies are loaded from Git without changing the checkout. Only
identifier lookup is replaced with a fixed local mapping; construction and
cleanup algorithms run unchanged. Controlled loop additions are synthetic.
"""

import argparse
import contextlib
import io
import json
import logging
from pathlib import Path
import runpy
import subprocess
import sys
import types
from unittest.mock import patch
import xml.etree.ElementTree as ET

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--baseline', default='9429581400412f3dc7e0c0105d7a8a8ef05a755c')
    parser.add_argument('--output', type=Path, default=ROOT / 'out/self-loop-comparison')
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    baseline_sha = subprocess.check_output(
        ['git', 'rev-parse', '--verify', f'{args.baseline}^{{commit}}'], cwd=ROOT, text=True,
    ).strip()
    source = subprocess.check_output(
        ['git', 'show', f'{baseline_sha}:neko/core/strategies.py'], cwd=ROOT, text=True,
    )

    # OmniPath may request server metadata on import. Disable HTTP throughout
    # this deterministic fixture comparison, including all construction runs.
    import requests
    logging.disable(logging.CRITICAL)
    with patch.object(requests.Session, 'send', side_effect=requests.ConnectionError('offline comparison')):
        import pandas as pd
        from graphviz import Digraph
        import neko.core.network as network_module
        from neko.core.network import Network
        from neko.core import strategies
        from neko.inputs import identifier_mapping

        before = types.ModuleType('neko.core._before_strategies')
        before.__package__ = 'neko.core'
        exec(compile(source, f'{baseline_sha}:strategies.py', 'exec'), before.__dict__)
        fixtures = runpy.run_path(str(ROOT / 'tests/test_connections.py'))
        basic = runpy.run_path(str(ROOT / 'tests/test_core.py'))['sample_df']()
        paths = fixtures['alternative_path_resource'].__wrapped__()
        a, b, x, y = [fixtures[key] for key in ('A', 'B', 'X', 'Y')]
        labels = {a: 'EGFR', b: 'KRAS', x: 'BRAF', y: 'MAP2K1',
                  fixtures['Z']: 'MAPK1', fixtures['W']: 'FOS'}
        additions = pd.DataFrame([
            dict(source=u, target=v, is_directed=True, is_stimulation=sign,
                 is_inhibition=not sign, form_complex=False,
                 references='Synthetic comparison control', type='control')
            for u, v, sign in [(a, a, True), (b, b, False), (b, a, True)]
        ])
        extended = pd.concat([paths, additions], ignore_index=True)
        atopo = pd.DataFrame([
            dict(source=u, target=v, is_directed=True, is_stimulation=True,
                 is_inhibition=False, form_complex=False)
            for u, v in [('A', 'C'), ('C', 'B'), ('C', 'C')]
        ])
        cases = [
            ('control', 'Repository control: three-node cycle',
             'Exact sample_df() from tests/test_core.py; no loops added.',
             basic, ['P1', 'P2', 'P3'], 'connect_nodes', {}),
            ('closure', 'Resource closure: reciprocal edges and self-regulation',
             'tests/test_connections.py fixture plus synthetic EGFR and KRAS self-loops and KRAS → EGFR.',
             extended, [a, b, x, y], 'connect_nodes', {}),
            ('completion', 'Complete connection: two shortest routes',
             'Same extended fixture; EGFR/KRAS seeds, all_shortest paths, maxlen=2, reuse_policy=none.',
             extended, [a, b], 'complete_connection',
             dict(path_policy='all_shortest', reuse_policy='none', maxlen=2)),
            ('single', 'Single-node network',
             'A single EGFR seed with the same synthetic resource-backed self-loop.',
             extended, [a], 'connect_nodes', {}),
            ('atopo', 'Atopo: preserve a self-regulating bridge node',
             'tests/test_self_interactions.py fixture; real upstream expansion from A to output B, without mocking traversal.',
             atopo, ['A'], 'connect_as_atopo', dict(outputs=['B'])),
        ]
        results, rows = [], []
        variants = [('before', 'Before · original default'),
                    ('default', 'After · loops=False (default)'),
                    ('loops', 'After · loops=True')]
        mapping = lambda node: [None, labels.get(node, node), node]
        with patch.object(network_module, 'mapping_node_identifier', mapping), \
             patch.object(identifier_mapping, 'to_uniprot', lambda node: node), \
             patch.object(identifier_mapping, 'to_genesymbol', lambda node: labels.get(node, node)):
            for slug, title, description, resource, seeds, method, options in cases:
                panels, baseline_edges = [], None
                for variant, label in variants:
                    net = Network(initial_nodes=seeds, resources=resource.copy())
                    module = before if variant == 'before' else strategies
                    kwargs = dict(options)
                    if variant != 'before':
                        kwargs['loops'] = variant == 'loops'
                    log = io.StringIO()
                    with contextlib.redirect_stdout(log):
                        getattr(module, method)(net, **kwargs)
                    edges = net.edges.to_dict('records')
                    edge_keys = {(row['source'], row['target']) for row in edges}
                    if baseline_edges is None:
                        baseline_edges = edge_keys
                    loop_count = sum(u == v for u, v in edge_keys)
                    counts = f'{len(net.nodes)} nodes · {len(edges)} edges · {loop_count} self-loops'
                    graph = Digraph(graph_attr=dict(rankdir='LR', bgcolor='white', pad='0.25'),
                                    node_attr=dict(shape='ellipse', style='filled', fillcolor='#eef3ff',
                                                   fontname='sans-serif', color='#64748b'),
                                    edge_attr=dict(fontname='sans-serif', arrowsize='0.8'))
                    for node in net.nodes.Uniprot:
                        graph.node(str(node), labels.get(node, node))
                    for row in edges:
                        key = (row['source'], row['target'])
                        added = key not in baseline_edges
                        graph.edge(*map(str, key), color='#c65d00' if added else '#334155',
                                   penwidth='2.5' if added else '1.6',
                                   arrowhead='tee' if row['Effect'] == 'inhibition' else 'normal')
                    stem = f'{slug}-{variant}'
                    svg = graph.pipe(format='svg').decode()
                    (args.output / f'{stem}.svg').write_text(svg)
                    graph.render(filename=str(args.output / stem), format='png', cleanup=True)
                    net.edges.to_csv(args.output / f'{stem}.tsv', sep='\t', index=False)
                    record = dict(example=slug, variant=variant, method=method, options=kwargs,
                                  nodes=net.nodes.Uniprot.tolist(), edge_count=len(edges),
                                  self_loops=loop_count, edges=edges, messages=log.getvalue(),
                                  added_edges=sorted(edge_keys - baseline_edges),
                                  removed_edges=sorted(baseline_edges - edge_keys))
                    results.append(record)
                    panels.append(dict(svg=svg, label=label, counts=counts, stem=stem))
                rows.append(dict(title=title, description=description, panels=panels))

    (args.output / 'results.json').write_text(json.dumps(
        dict(baseline_commit=baseline_sha, examples=results), indent=2, default=str,
    ) + '\n')
    html = ['<!doctype html><meta charset="utf-8"><title>NeKo self-loop comparison</title>',
            '<style>body{font:16px system-ui;color:#172033;background:#f5f7fb;margin:32px auto;max-width:1400px;padding:0 24px}h1{font-size:32px}p{line-height:1.5}.row{display:grid;grid-template-columns:repeat(3,1fr);gap:16px}.panel{background:white;border:1px solid #d9e0ec;border-radius:12px;padding:18px}.panel svg{width:100%;height:260px}.counts{color:#516077}section{margin:36px 0}a{color:#2254aa}@media(max-width:850px){.row{grid-template-columns:1fr}}</style>',
            '<h1>NeKo · before and after</h1>',
            f'<p>Baseline: <code>{baseline_sha[:12]}</code>. Compared with the current working tree.</p>',
            '<p>All runs use fixed repository test resources. Controlled additions are synthetic test interactions, not biological evidence. Only identifier lookup is replaced locally; the real construction and cleanup algorithms run offline.</p>',
            '<p><b style="color:#c65d00">Orange edges</b> were absent from the original result. A bar arrowhead denotes inhibition. Reciprocal arrows remain separate edges. <code>loops=False</code> skips adding self-loops in closure/completion; Atopo also removes disallowed self-loops during cleanup.</p>',
            '<p><a href="overview.svg">Full comparison SVG</a> · <a href="results.json">Results and edge differences</a></p>']
    ns = 'http://www.w3.org/2000/svg'
    ET.register_namespace('', ns)
    overview = ET.Element(f'{{{ns}}}svg', width='1440', height=str(100 + 410 * len(rows)),
                          viewBox=f'0 0 1440 {100 + 410 * len(rows)}')
    ET.SubElement(overview, f'{{{ns}}}rect', width='100%', height='100%', fill='white')
    def text(x, y, content, size=18):
        element = ET.SubElement(overview, f'{{{ns}}}text', x=str(x), y=str(y),
                                fill='#172033', attrib={'font-family': 'sans-serif', 'font-size': str(size)})
        element.text = content
    text(25, 40, 'NeKo self-loop comparison · orange = added edge · bar arrow = inhibition', 26)
    for index, row in enumerate(rows):
        html.extend([f'<section><h2>{row["title"]}</h2><p>{row["description"]}</p><div class="row">'])
        top = 80 + index * 410
        text(25, top + 15, row['title'], 23)
        for col, panel in enumerate(row['panels']):
            html.extend([f'<div class="panel"><b>{panel["label"]}</b><p class="counts">{panel["counts"]}</p>',
                         panel['svg'], f'<a href="{panel["stem"]}.png">PNG</a> · <a href="{panel["stem"]}.tsv">Edges TSV</a></div>'])
            x = 25 + col * 475
            text(x, top + 55, panel['label'])
            text(x, top + 82, panel['counts'], 16)
            nested = ET.fromstring(panel['svg'])
            nested.set('x', str(x)); nested.set('y', str(top + 100))
            nested.set('width', '440'); nested.set('height', '270')
            overview.append(nested)
        html.append('</div></section>')
    (args.output / 'index.html').write_text('\n'.join(html))
    ET.ElementTree(overview).write(args.output / 'overview.svg', encoding='unicode')
    print(args.output / 'index.html')
    for record in results:
        print(record['example'], record['variant'], len(record['nodes']), record['edge_count'], record['self_loops'])


if __name__ == '__main__':
    main()
