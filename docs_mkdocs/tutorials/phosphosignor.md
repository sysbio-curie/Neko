# PhosphoSIGNOR networks

For a runnable comparison with PhosphoSitePlus, including graphs, evidence
merging and candidate Boolean export, see
[Tutorial 5: Phosphosite Network](5_build_phosphosite_network.ipynb).

[PhosphoSIGNOR](https://signor.uniroma2.it/PhosphoSIGNOR/tutorial/) provides
site-resolved access to SIGNOR's curated phosphorylation and dephosphorylation
evidence. NeKo offers two views through the usual input → `Universe` →
`Network` → export workflow.

## Choose a representation

```python
from neko.inputs import phosphosignor
from neko.core.network import Network
from neko._outputs.exports import Exports

# Protein-to-protein functional effects, including unsigned evidence.
activity = phosphosignor()

# Explicit phosphorylated states between enzymes and their substrates.
sites = phosphosignor(representation="phosphosite")
```

| View | Nodes and edges | Interpretation |
| --- | --- | --- |
| `activity` (default) | Enzyme → substrate protein | The curated net functional effect of the enzyme |
| `phosphosite` | Enzyme → phosphorylated site → substrate protein | Modification of a site state, followed by its functional consequence |

In the site view, kinase → site is positive and phosphatase → site is negative.
The site → protein sign is derived from the original net effect. For
dephosphorylation it is reversed: removing an inhibitory phosphate activates
the protein. An unknown consequence remains unsigned; the enzyme → site edge
still has a known modification sign.

The protein-level view includes activity, abundance/stability, and unspecified
functional effects by default. Their original qualifiers remain in the
evidence metadata. `effect_scope="activity"` selects only records explicitly
annotated as increasing or decreasing activity, excluding unqualified and
unknown effects as well as abundance changes.

## Data sources, caches and offline input

Functional signs come from SIGNOR's rich release, reusing NeKo's existing
validated SIGNOR interaction and entity-dictionary caches. The compact
[PhosphoSIGNOR API](https://signor.uniroma2.it/PhosphoSIGNOR/apis/) is not used
to infer consequences: its PTM expansion can assign a sign to an originally
unknown effect and does not retain activity versus quantity qualifiers.

Pass a **rich SIGNOR TSV**, or an equivalent DataFrame, for reproducible offline
loading. A nine-column compact PTM API export cannot replace that input.

```python
sites = phosphosignor(
    path="SIGNOR_Human.tsv",
    representation="phosphosite",
    # Optional preloaded dictionaries for SIGNOR families/complexes:
    entity_dictionaries=dictionaries,
)
```

Dictionaries are needed only if the selected records contain SIGNOR-specific
entity IDs. They use the existing SIGNOR normalization rules; an unresolved
complex or family is never silently expanded into independent protein events.
`normalize_entities=False` preserves raw group IDs when needed.

Scores are optional. `include_scores=True` loads a separately validated
PhosphoSIGNOR score cache or fetches the bulk API. Alternatively supply its
local TSV/DataFrame with `scores=...`. Conflicting or out-of-range scores fail
validation. Missing matches remain unscored. Scores never supply a missing
functional effect or resolve opposing evidence. An explicitly requested score
download failure raises an error rather than silently returning unscored data.

Set `NEKO_CACHE_DIR` to change the shared cache root. Without it, NeKo uses the
platform's user cache. All network access occurs when an adapter is called.

## Site identities and exclusions

Default site identities are accession-based, such as `P06493_Y15`, with the
display label `CDK1_Y15`. Network construction accepts these identities,
unambiguous gene/site labels and original API spellings such as
`P06493_phTyr15`. Labels already present in the source are resolved offline.
Different accessions with the same display name keep their accession labels;
ambiguous aliases are not used to merge them.

Serine, threonine, tyrosine and histidine are supported, including whitespace
variants such as `Tyr 132`. Missing sites, unrecognized residues and collective
annotations such as `Ser189; Ser283` are excluded from the site view and
reported in:

```python
report = sites.interactions.attrs["phosphosignor"]
excluded = report["excluded_records"]
```

These records remain available in the protein-level view. A collective
observation is not evidence that either individual site independently has the
reported effect, so NeKo does not split it automatically.

For compatibility with PSP's gene-symbol endpoints, request
`identifiers="genesymbol"` explicitly before combining tables:

```python
from neko.inputs import Universe, phosphosite

signor_sites = phosphosignor(
    representation="phosphosite", identifiers="genesymbol", effect_scope="activity",
)
psp_sites = phosphosite()
combined = Universe(
    [signor_sites.interactions, psp_sites.interactions],
    merge_effects=True,
    name="PSP + PhosphoSIGNOR",
)
```

This aligns naming; it does not reconcile isoform numbering. The explicit
`merge_effects=True` option unions signs and preserves evidence from both
providers, independently of their input order. A known SIGNOR consequence can
support a site whose PSP consequence is unknown. Opposing consequences remain
bimodal, and combined consensus flags require unopposed known signs. Conflicting
endpoint aliases raise an error so accession and gene-symbol naming cannot be
silently mixed. Without this option, `Universe` retains its existing resource
concatenation policy. Node labels and aliases are preserved and conflicting
aliases rejected in both modes. Evidence aggregation rejects a pair that mixes
complex membership and signed regulation rather than silently losing a
mandatory complex-member constraint during Boolean export.

The example restricts SIGNOR consequences to explicitly annotated activity
effects to match PSP's activity interpretation. Use `effect_scope="all"` when
other functional consequences are also wanted, keeping their qualifiers for
review rather than interpreting abundance/stability changes as activity changes.

The corrected PSP adapter always makes kinase → phosphorylated-site edges
positive. PSP activity annotations determine only site → protein effects.
Missing consequences remain unsigned instead of removing the known kinase
event; graph construction can explicitly request `only_signed=True`. Opposing
PSP activity annotations remain bimodal, and original PSP records are retained
in provenance. These changes can increase the resource size and change Boolean
rules relative to earlier versions.

PhosphoSIGNOR and ordinary SIGNOR share evidence: repeated SIGNOR interaction
IDs are not independent support. A cross-source union also does not imply that
PSP and SIGNOR drew on independent publications. Preserve the source/context
metadata when reviewing apparent agreement or conflict.

## Build and export candidate Boolean models

```python
net = Network(
    initial_nodes=["WEE1", "CDC25A", "CDK1_Y15", "CDK1"],
    resources=sites,
)
net.connect_nodes(only_signed=True)
Exports(net).export_bnet("cell_cycle_sites.bnet", n=1, strict=True)
```

The site node means **phosphorylated state**, not a reaction rate. BNet can
represent that Boolean variable, but the signed graph does not uniquely
specify its update rule. NeKo's existing rule policy uses OR activators and
dominant inhibitors. For example, if only the WEE1 and CDC25A modification
edges are selected, it gives `CDK1_Y15 = WEE1 & !CDC25A`.

`strict=True` rejects unsigned edges; it does not certify the biological rules
or resolve bimodal edges. Bimodal interactions still generate sign variants,
limited by `n`. Inhibition-only protein rules assume baseline activity when
inhibitors are absent, and need review alongside any other activation
requirements. See [export assumptions](../api/exports.md).

## Inspect evidence and conflicts

`interactions.resource_metadata` preserves each contributing SIGNOR record,
including the original IDs, effect, mechanism, residue, sequence, experimental
taxon/context, PubMed reference and optional score. Pair-level flags preserve
opposing evidence as bimodal rather than choosing a sign from the first row.
Consensus flags use the existing SIGNOR majority policy, counting each
interaction ID once. Experimental taxonomy is preserved as reported; the
adapter does not interpret it as a guarantee of the endpoint protein's species.

Selected resource metadata is copied into edge `Provenance`, so it survives
history snapshots, SIF provenance comments and the JSON companions of BNet
exports. These metadata remain necessary because BNet rules cannot encode
evidence qualifiers themselves.

SIGNOR data is distributed under
[CC BY 4.0](https://signor.uniroma2.it/about/). Cite the SIGNOR 4.0 publication
listed there when using this resource.
