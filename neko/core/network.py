from __future__ import annotations
from ..inputs import _universe, chebi_mapping
from .._methods.enrichment_methods import Connections
import copy
import warnings
from contextlib import contextmanager
from functools import wraps
from .._annotations.gene_ontology import Ontology
from .tools import *
from .node import Node
from .edge import Edge
from .network_state import NetworkState
from .strategy_options import (
    PATH_POLICIES,
    REUSE_POLICIES,
    PathPolicy,
    ReusePolicy,
    UNSET,
)
from typing import Optional
from typing_extensions import Literal
from itertools import combinations
from .algorithms.graph_traversal import bfs_algorithm as _bfs_algorithm
from .algorithms.graph_traversal import dfs_algorithm as _dfs_algorithm
import pandas as pd
from . import history as _history
from .curation import InteractionEdit, InteractionEditError, InteractionEditResult

_METADATA_PREVIEW = 120


def _truncate_repr(value, limit=_METADATA_PREVIEW):
    text = repr(value)
    if len(text) > limit:
        text = text[: limit - 1] + "…"
    return text


def _record_state_operation(method):
    @wraps(method)
    def wrapper(self, *args, **kwargs):
        if method.__name__.startswith(("connect_", "complete_connection")) and not getattr(self, "_resources_available", True):
            raise ValueError("Supply resources when loading history before constructing connections.")
        if not getattr(self, "_history_enabled", True):
            result = method(self, *args, **kwargs)
            self.sync_nodes_from_df()
            self.sync_edges_from_df()
            return result

        if getattr(self, "_is_initializing", False):
            return method(self, *args, **kwargs)

        depth = getattr(self, "_auto_state_depth", 0)

        # The outer decorated operation records the complete state change.
        # Nested operations must not recompute full DataFrame fingerprints for
        # every added edge or node; they never create independent snapshots.
        if depth > 0:
            return method(self, *args, **kwargs)

        self._auto_state_depth = depth + 1
        self._transition_context = {"operations": [], "stack": [], "reasons": []}
        before_nodes = _history.frame_fingerprint(self.nodes)
        before_edges = _history.frame_fingerprint(self.edges)
        self._transition_context["untracked_changes"] = not _history.working_state_matches_current(
            self, working_fingerprints=(before_nodes, before_edges),
        )
        before_initial_nodes = copy.deepcopy(self.initial_nodes)

        try:
            try:
                result = method(self, *args, **kwargs)
            finally:
                self._auto_state_depth = depth

            if getattr(self, "_is_initializing", False):
                return result

            after_nodes = _history.frame_fingerprint(self.nodes)
            after_edges = _history.frame_fingerprint(self.edges)

            if after_nodes != before_nodes or after_edges != before_edges or before_initial_nodes != self.initial_nodes:
                metadata = self._prepare_history_metadata(method.__name__, args, kwargs)
                metadata["parameters"] = _history.bound_parameters(method, self, *args, **kwargs)
                self.sync_nodes_from_df()
                self.sync_edges_from_df()
                state_id = self.save_state(metadata=metadata)
                # The snapshot copies the frames just fingerprinted; the next
                # operation compares against it without serializing it again.
                _history.state_fingerprints(self._states[state_id], known=(after_nodes, after_edges))
        finally:
            # Never leave a stale context behind for a later save_state().
            self._transition_context = None

        return result

    return wrapper


class Network:
    """
    A molecular interaction network.

        The `Network` object is the central organizing component of the `neko`
        module. It is the subject of all operations implemented here, including
        topological algorithms, graph analysis, network visualization and
        integration of database knowledge.

    Args:
        initial_nodes: A list of initial nodes to be added to the network.
        sif_file: A SIF (Simple Interaction Format) file to load the network from.
        resources: A pandas DataFrame containing the resources database.

    Methods:
    """

    def __init__(
            self,
            initial_nodes: list[str] = None,
            sif_file=None,
            resources=None,
            *,
            database_name=None,
        ):

        self._init_args = locals()
        del self._init_args['self']
        self.nodes = pd.DataFrame(columns=["Genesymbol", "Uniprot", "Type"])
        self.edges = pd.DataFrame(columns=["source", "target", "Type", "Effect", "References"])
        # Internal object-based storage
        self._node_objs = set()  # Set of Node objects
        self._edge_objs = set()  # Set of Edge objects
        self.initial_nodes = initial_nodes
        self._ontology = Ontology()
        # --- NetworkState history tracking ---
        self._states: dict[int, NetworkState] = {}
        self._state_metadata: dict[int, dict] = {}
        self._state_log: list[int] = []
        self._state_counter: int = 0
        self._current_state_id: Optional[int] = None
        self._root_state_id: Optional[int] = None
        self._auto_state_depth: int = 0
        self._history_enabled: bool = True
        self._max_history: Optional[int] = None
        self._pruned_state_ids = []
        self._transition_context = None
        self._resources_available = True
        self._is_initializing = True
        self._populate()
        self._is_initializing = False

    def _add_node_obj(self, genesymbol, uniprot, node_type="NaN", metadata=None):
        node_id = uniprot if pd.notna(uniprot) else genesymbol
        node_metadata = dict(metadata or {})
        node_metadata.setdefault("Genesymbol", genesymbol)
        node = Node(
            node_id=node_id,
            node_type=node_type,
            metadata=node_metadata,
        )
        self._node_objs.add(node)
        return node

    def _add_edge_obj(self, source, target, interaction_type="undefined", effect=None, references=None, metadata=None):
        edge_metadata = dict(metadata or {})
        edge_metadata.setdefault("Effect", effect)
        edge = Edge(
            source=source,
            target=target,
            interaction_type=interaction_type,
            evidence=references,
            metadata=edge_metadata,
        )
        self._edge_objs.add(edge)
        return edge

    def nodes_as_objects(self):
        return self._node_objs

    def edges_as_objects(self):
        return self._edge_objs

    def sync_nodes_from_df(self):
        self._node_objs = set()
        for _, row in self.nodes.iterrows():
            self._add_node_obj(row["Genesymbol"], row["Uniprot"], row.get("Type", "NaN"))

    def sync_edges_from_df(self):
        self._edge_objs = set()
        for _, row in self.edges.iterrows():
            edge = self._add_edge_obj(row["source"], row["target"], _history.json_value(row.get("Type", "undefined")),
                                      _history.json_value(row.get("Effect")), _history.json_value(row.get("References")),
                                      metadata={"Provenance": _history.provenance(row)})
            edge.database = edge.metadata["Provenance"]["original"].get("database_name")

    def sync_nodes_to_df(self):
        self.nodes = pd.DataFrame([
            {"Genesymbol": n.metadata.get("Genesymbol", n.id), "Uniprot": n.id, "Type": n.type}
            for n in self._node_objs
        ])

    def sync_edges_to_df(self):
        self.edges = pd.DataFrame([
            {"source": e.source, "target": e.target, "Type": e.interaction_type, "Effect": e.metadata.get("Effect"), "References": e.evidence,
             "Provenance": copy.deepcopy(e.metadata.get("Provenance"))}
            for e in self._edge_objs
        ])

    def _populate(self):

        resources = self._init_args['resources']
        if resources is None:
            resources = 'omnipath'
        universe = _universe.network_universe(resources)
        supplied_name = self._init_args['database_name']
        loader_name = universe.database_name
        if supplied_name is not None and (not isinstance(supplied_name, str) or not supplied_name.strip()):
            raise ValueError("database_name must be a nonempty string or None.")
        supplied_name = supplied_name.strip() if supplied_name else None
        if supplied_name and loader_name and supplied_name.casefold() != loader_name.casefold():
            raise ValueError("database_name conflicts with the resource loader identity.")
        self._database_name = loader_name or supplied_name
        self.resources = universe.interactions
        self._resource_nodes = set(self.resources["source"].dropna())
        self._resource_nodes.update(self.resources["target"].dropna())

        # Resolve all ChEBI labels in one pass. The canonical accessions stay
        # usable even when this optional, best-effort enrichment is offline.
        chebi_mapping.ensure_names(
            chebi_mapping.identifiers_in_frame(self.resources),
        )

        # Resolve all ChEBI labels in one pass. The canonical accessions stay
        # usable even when this optional, best-effort enrichment is offline.
        chebi_mapping.ensure_names(
            chebi_mapping.identifiers_in_frame(self.resources),
        )

        self.seed_mapping = {}
        if self.initial_nodes:
            nodes_found = []
            for node in self.initial_nodes:
                self.seed_mapping[node] = None
                if self.add_node(node):
                    identifiers = self.mapping_node_identifier(node)
                    candidates = {
                        identifier
                        for identifier in (node, *identifiers)
                        if identifier is not None
                    }
                    matching_nodes = self.nodes[
                        self.nodes[['Genesymbol', 'Uniprot']]
                        .isin(candidates)
                        .any(axis=1)
                    ]
                    canonical = (
                        matching_nodes.iloc[0]['Genesymbol']
                        if not matching_nodes.empty
                        else identifiers[0] or identifiers[1] or node
                    )
                    nodes_found.append(canonical)
                    self.seed_mapping[node] = canonical
            self.initial_nodes = list(dict.fromkeys(nodes_found))
            self._drop_missing_nodes()
            self.nodes.reset_index(inplace=True, drop=True)

        elif sif_file := self._init_args['sif_file']:
            self.initial_nodes = []
            self._load_network_from_sif(sif_file)

        self._connect = Connections(self.resources)
        self._algorithms = {
            'dfs': self.dfs_algorithm,
            'bfs': self.bfs_algorithm,
        }
        if self._state_counter == 0:
            self.save_state(metadata={"label": "initial", "method": "__init__", "parameters": {
                "initial_nodes": copy.deepcopy(self._init_args['initial_nodes']),
                "sif_file": str(self._init_args['sif_file']) if self._init_args['sif_file'] else None,
                "database_name": self.database_name,
                "seed_mapping": dict(self.seed_mapping),
            }})

    @property
    def database_name(self):
        """Database selected at construction; not the origin of every edge."""
        return self._database_name

    def edit_interactions(self, edits: list[InteractionEdit], expected_state_id: Optional[int] = None) -> InteractionEditResult:
        """Atomically curate existing endpoints with explicit manual evidence.

        See :mod:`neko.core.curation` and the interaction-curation guide for
        request/result schemas and stable InteractionEditError codes.
        """
        from .curation import edit_interactions
        return edit_interactions(self, edits, expected_state_id)

    def export_history(self, path, *, pretty=False):
        """Write all retained states, working state, provenance and ancestry."""
        return _history.write_json(
            path, self.history_dict(), pretty=pretty, _normalized=True,
        )

    def history_dict(self) -> dict:
        """Return the independent JSON-compatible payload used by export_history."""
        return _history.history_payload(self)

    def history_status(self) -> dict:
        """Inspect pruning and working changes without serializing past states."""
        return {
            "pruned_state_count": len(self._pruned_state_ids),
            "working_state_matches_current": _history.working_state_matches_current(self),
        }

    def get_state(self, state_id: Optional[int] = None) -> dict:
        """Read one exact saved state without checkout or mutable internal references."""
        state_id = self.current_state_id if state_id is None else state_id
        if type(state_id) is not int:
            raise ValueError("state_id must be an integer.")
        state = self._get_state(state_id)
        return {
            "id": state_id, "current": state_id == self.current_state_id,
            "parent_ids": list(state.parent_ids), "children_ids": list(state.children_ids),
            "nodes": _history.frame_payload(state.nodes), "edges": _history.frame_payload(state.edges),
            "metadata": _history.json_value(state.metadata),
        }

    @classmethod
    def from_history(cls, path, resources=None):
        """Restore stored history offline; resources are needed for growth."""
        return _history.load_history(cls, path, resources)

    def copy(self):
        new_instance = copy.deepcopy(self)
        new_instance.nodes = _history.copy_frame(self.nodes)
        new_instance.edges = _history.copy_frame(self.edges)
        for sid, state in getattr(self, "_states", {}).items():
            new_instance._states[sid].nodes = _history.copy_frame(state.nodes)
            new_instance._states[sid].edges = _history.copy_frame(state.edges)
        return new_instance

    def __setstate__(self, state):
        """Keep existing serialized Network objects usable without invented history."""
        self.__dict__.update(state)
        self.__dict__.setdefault("_database_name", None)
        self.__dict__.setdefault("_resources_available", True)
        self.__dict__.setdefault("_pruned_state_ids", [])
        self.__dict__.setdefault("_transition_context", None)
        self.__dict__.setdefault("seed_mapping", {})
        if "_states" not in state:
            # Pickled before history existed: start an empty history, so the
            # next change becomes the root state instead of failing.
            self.__dict__.update(
                _states={}, _state_metadata={}, _state_log=[], _state_counter=0,
                _current_state_id=None, _root_state_id=None, _auto_state_depth=0,
                _history_enabled=True, _max_history=None,
            )
            return
        for snapshot in self._states.values():
            if "transition" not in snapshot.metadata:
                snapshot.metadata["transition"] = {
                    "parent_state_id": None,
                    "operations": [], "inclusion_reasons": [],
                    "explanation_status": "unavailable",
                    "limitations": [
                        "This historical snapshot predates structured explanations. "
                        "Original inclusion reasons, initial seeds and retention gaps are unknown."
                    ],
                }
        self._state_metadata = {sid: snapshot.metadata for sid, snapshot in self._states.items()}

    def check_nodes(self, nodes: list[str]) -> list[str]:
        """
        This function checks if the nodes exist in the resources database and returns the nodes that are present.

        Args:
            - nodes: A list of node identifiers (strings). These are the nodes to be checked.

        Returns:
            - A list[str] of node identifiers that are present in the resources database.
        """
        return [node for node in nodes if node in self._resource_nodes]

    def check_node(self, node: str) -> bool:
        """
        This function checks if a node exists in the resources' database.

        Args:
            - node: A string representing the node to be checked.

        Returns:
            - A boolean indicating whether the node exists in the resources' database.
        """
        return True if self.check_nodes([node]) else False

    def _drop_missing_nodes(self) -> None:
        """
        This function drops the nodes that are not present in the resources database and issues a warning with the
        name of the missing nodes.

        The function works as follows:
        1. It first calls the `check_nodes` function to get a list of nodes that exist in the resources' database.
        2. It then finds the nodes in the network that are not in this list, and removes them from the network.
        3. If there are any missing nodes, it issues a ``UserWarning`` with their names.

        This function does not return anything. It modifies the `nodes` attribute of the `Network` object in-place.
        """
        # Get the list of nodes that exist in the resources database
        existing_nodes = list(set(self.check_nodes(self.nodes["Uniprot"].tolist()))
                              |
                              set(self.check_nodes(self.nodes["Genesymbol"].tolist())))

        # Create a mask for nodes that exist in either Uniprot or Genesymbol lists
        existing_mask = self.nodes["Uniprot"].isin(existing_nodes) | self.nodes["Genesymbol"].isin(existing_nodes)
        # Identify removed nodes
        removed_nodes = self.nodes[~existing_mask]

        # Print a warning with the name of the missing nodes
        if not removed_nodes.empty:
            missing_uniprot = removed_nodes["Uniprot"].tolist()
            missing_genesymbol = removed_nodes["Genesymbol"].tolist()
            missing_identifiers = list(set(missing_uniprot + missing_genesymbol))  # Remove duplicates
            warnings.warn(
                "The following nodes were not found in the resources database and have been removed from the "
                "network: " + ", ".join(str(node) for node in missing_identifiers if pd.notna(node)),
                stacklevel=2,
            )
        # Keep only the nodes that exist in the resources database
        self.nodes = self.nodes[existing_mask]

        return

    @_record_state_operation
    def add_node(self, node: str, from_sif: bool = False) -> bool:
        """
        Adds a node to the network. The node is added to the nodes DataFrame of the network. The function checks the
        syntax for the genesymbol to ensure it is correct. If the node is a complex, it is added with the
        'Genesymbol' as the complex string and 'Uniprot' as the node. Otherwise, it is added with the 'Genesymbol' as
        the genesymbol and 'Uniprot' as the uniprot. The 'Type' is set as 'NaN' for all new nodes.

        Args:
            - node: A string representing the node to be added. The node can be represented by either its
                    Genesymbol or Uniprot identifier.

        Returns:
            - None.
        """

        if from_sif:
            # check that the new entry node can be translated using the function mapping node identifier (all the
            # output of the function should be None) if it cannot be translated, print an error message but add the
            # node to the network anyway

            complex_string, genesymbol, uniprot = self.mapping_node_identifier(node)
            if not complex_string and not genesymbol and not uniprot:
                print("Error: node %s could not be automatically translated" % node)
            # Complexes have a display name but no gene symbol. Keep the
            # original SIF identifier for labels without a mapped accession.
            new_entry = {
                "Genesymbol": complex_string or genesymbol or node,
                "Uniprot": uniprot or node,
                "Type": "NaN",
            }
            self.nodes.loc[len(self.nodes)] = new_entry
            self.nodes = self.nodes.drop_duplicates().reset_index(drop=True)
            self._add_node_obj(new_entry["Genesymbol"], new_entry["Uniprot"], "NaN")
            self.initial_nodes = list(dict.fromkeys(
                [*(self.initial_nodes or []), new_entry["Genesymbol"]]
            ))
            return True
        complex_string, genesymbol, uniprot = self.mapping_node_identifier(node)

        # The identifier stored in ``Uniprot`` is also the identifier used by
        # resource edges. Prefer the caller's exact identifier when the
        # resource uses it (e.g. PhosphoSitePlus gene symbols and sites), and
        # otherwise use its translated UniProt or display identifier.
        resource_identifier = next(
            (
                identifier
                for identifier in (node, uniprot, genesymbol)
                if identifier is not None and self.check_node(identifier)
            ),
            None,
        )

        if resource_identifier is None:
            warnings.warn(
                f"Node {node!r} is not present in the resources database and was not added.",
                stacklevel=2,
            )
            return False

        new_entry = {
            "Genesymbol": complex_string or genesymbol or node,
            "Uniprot": resource_identifier,
            "Type": "NaN",
        }
        self.nodes.loc[len(self.nodes)] = new_entry
        self.nodes = self.nodes.drop_duplicates().reset_index(drop=True)
        self._add_node_obj(new_entry["Genesymbol"], new_entry["Uniprot"], new_entry["Type"])
        return True

    @_record_state_operation
    def remove_node(self, node: str) -> None:
        """
        Removes a node from the network. The node is removed from both the list of nodes and the list of edges.

        Args:
            - node: A string representing the node to be removed. The node can be represented by either its
                    Genesymbol or Uniprot identifier.

        Returns:
            - None
        """
        if node is None or (not isinstance(node, str) and pd.isna(node)):
            return

        matching_nodes = self.nodes[
            (self.nodes["Genesymbol"] == node)
            | (self.nodes["Uniprot"] == node)
        ]
        identifiers = {node}
        identifiers.update(
            value
            for value in matching_nodes[["Genesymbol", "Uniprot"]].stack()
            if pd.notna(value)
        )

        if matching_nodes.empty:
            translated = self.mapping_node_identifier(node)
            identifiers.update(value for value in translated if value is not None)

        self.nodes = self.nodes[
            ~self.nodes[["Genesymbol", "Uniprot"]]
            .isin(identifiers)
            .any(axis=1)
        ]
        self.edges = self.edges[
            ~self.edges[["source", "target"]]
            .isin(identifiers)
            .any(axis=1)
        ]

        return

    @_record_state_operation
    def add_edge(self, edge: pd.DataFrame) -> None:
        """
        This method adds an interaction to the list of interactions while converting it to the NeKo-network format.
        It checks if the edge represents inhibition or stimulation and sets the effect accordingly. It also checks if the
        nodes involved in the interaction are already present in the network, if not, it adds them.

        Args:
            - edge: A pandas DataFrame representing the interaction. The DataFrame should contain columns for
            'source', 'target', 'type', and 'references'. The 'source' and 'target' columns represent the nodes involved
            in the interaction. The 'type' column represents the type of interaction. The 'references' column contains
            the references for the interaction.

        Returns:
            - None
        """

        # Check if the edge represents inhibition or stimulation and set the effect accordingly
        effect = check_sign(edge)
        references = edge["references"].values[0] if "references" in edge.columns else None
        edge_type = edge["type"].values[0] if "type" in edge.columns else None
        df_edge = pd.DataFrame({
            "source": edge["source"],
            "target": edge["target"],
            "Type": edge_type,
            "Effect": effect,
            "References": references
        })

        # Convert the "Uniprot" column to a set for efficient membership test
        uniprot_nodes = set(self.nodes["Uniprot"].unique())

        # Stage endpoint additions so a rejected node cannot leave a dangling
        # edge or a partially expanded network through this legacy interface.
        old_nodes = _history.copy_frame(self.nodes)
        old_initial = copy.deepcopy(self.initial_nodes)
        try:
            for endpoint in dict.fromkeys([*edge["source"], *edge["target"]]):
                if endpoint not in uniprot_nodes:
                    if not self.add_node(endpoint) or endpoint not in set(self.nodes["Uniprot"].dropna()):
                        raise ValueError(f"Cannot add edge: endpoint {endpoint!r} was rejected.")
                    uniprot_nodes.add(endpoint)
        except Exception:
            self.nodes = old_nodes
            self.initial_nodes = old_initial
            self.sync_nodes_from_df()
            raise

        # Supplied low-level rows have unknown origin unless an explicit
        # resource construction operation selected them.
        df_edge["Provenance"] = [_history.provenance(row) for row in _history.records(df_edge)]

        self.edges = pd.concat([self.edges, df_edge], ignore_index=True)
        self.edges = consolidate_edges(self.edges)
        self.sync_edges_from_df()
        return

    def _add_resource_interactions(self, interactions: pd.DataFrame) -> None:
        """Add a batch of resource interactions with one consolidation pass.

        Resource adapters may retain multiple evidence rows for a directed
        source-target pair. ``add_edge`` historically derives the working sign,
        type, and references from the first such row and then consolidates the
        resulting working edges. This helper preserves that behavior while
        avoiding one full DataFrame rebuild per interaction.
        """

        if interactions.empty:
            return

        additions = []
        for (_, _), group in interactions.groupby(
                ["source", "target"],
                sort=False,
                dropna=False,
            ):
            first = group.iloc[0]
            additions.append({
                "source": first["source"],
                "target": first["target"],
                "Type": first.get("type"),
                "Effect": check_sign(first),
                "References": first.get("references"),
            })
            additions[-1]["Provenance"] = _history.provenance(
                {**additions[-1], "resource_metadata": first.get("resource_metadata")},
                "resource", self.database_name,
            )
            # Retain parallel evidence without changing the established
            # first-row policy for the working effect and References column.
            originals = []
            for _, evidence in group.iterrows():
                original = _history.provenance({"Effect": check_sign(evidence),
                                                "References": evidence.get("references"),
                                                "resource_metadata": evidence.get("resource_metadata")},
                                               "resource", self.database_name)["original"]
                if original not in originals:
                    originals.append(original)
            if len(originals) > 1:
                additions[-1]["Provenance"]["originals"] = originals

        if not additions:
            return

        existing_nodes = set(self.nodes["Uniprot"].dropna())
        for addition in additions:
            for endpoint in (addition["source"], addition["target"]):
                if endpoint not in existing_nodes and self.add_node(endpoint):
                    existing_nodes.update(self.nodes["Uniprot"].dropna())

        additions = [row for row in additions if row["source"] in existing_nodes and row["target"] in existing_nodes]
        new_edges = pd.DataFrame(additions)
        self.edges = pd.concat([self.edges, new_edges], ignore_index=True)
        self.edges = consolidate_edges(self.edges)
        self.sync_edges_from_df()

    @_record_state_operation
    def remove_edge(self, node1: str, node2: str) -> None:
        """
        This function removes an edge from the network. It takes the source node and target node as input and removes
        the edge from the edges DataFrame.

        Args:
            - node1: A string representing the source node of the edge.
            - node2: A string representing the target node of the edge.

        Returns:
            - None
        """
        # check if node1 and node2 are in genesymbol format or uniprot format
        if self.check_gene_list_format([node1]):
            node1 = self.mapping_node_identifier(node1)[2]
        if self.check_gene_list_format([node2]):
            node2 = self.mapping_node_identifier(node2)[2]

        # Remove the edge from the edges DataFrame, if the effect or the nodes are not present, print a warning
        if not self.edges[(self.edges["source"] == node1) & (self.edges["target"] == node2)].empty:
            self.edges = self.edges[~((self.edges["source"] == node1) & (self.edges["target"] == node2))]
        else:
            print("Warning: The edge does not exist in the network, check syntax for ",
                  self.mapping_node_identifier(node1)[1], " and ", self.mapping_node_identifier(node2)[1])
        return

    @_record_state_operation
    def remove_disconnected_nodes(self) -> None:
        """
        This function removes nodes from the network that are not connected to any other nodes.

        Returns:
        None. The function modifies the network object in-place by removing the disconnected nodes from the nodes DataFrame.
        """
        # Get the list of nodes that are not connected to any other nodes
        disconnected_nodes = self.nodes[~self.nodes["Uniprot"].isin(self.edges["source"]) &
                                        ~self.nodes["Uniprot"].isin(self.edges["target"])]

        # Remove the disconnected nodes from the nodes DataFrame
        self.nodes = self.nodes[~self.nodes["Uniprot"].isin(disconnected_nodes["Uniprot"])]

        return

    @_record_state_operation
    def modify_node_name(self, old_name: str, new_name: str,
                         type: Literal['Genesymbol'] = 'Genesymbol'
                         ) -> None:
        """Change a node label without changing its network identifier.

        ``Uniprot`` values, edge endpoints, resource identifiers, and initial
        seed names are deliberately preserved. A dedicated display-label
        column should eventually replace this use of ``Genesymbol``.
        """

        if type != 'Genesymbol':
            raise ValueError(
                "modify_node_name only supports type='Genesymbol'; "
                "network identifiers cannot be renamed safely."
            )
        if not isinstance(old_name, str) or not old_name.strip():
            raise ValueError('old_name must be a non-empty string.')
        if not isinstance(new_name, str) or not new_name.strip():
            raise ValueError('new_name must be a non-empty string.')
        if new_name != new_name.strip():
            raise ValueError(
                'new_name must not contain leading or trailing whitespace.'
            )

        matching_nodes = self.nodes["Genesymbol"] == old_name
        if not matching_nodes.any():
            raise ValueError(f"Node label {old_name!r} is not in the network.")

        conflicting_nodes = (
            (self.nodes["Genesymbol"] == new_name)
            & ~matching_nodes
        )
        if conflicting_nodes.any():
            raise ValueError(
                f"Node label {new_name!r} is already used by another node."
            )

        self.nodes.loc[matching_nodes, "Genesymbol"] = new_name
        self.sync_nodes_from_df()

    def print_my_paths(self,
                       node1: str,
                       node2: str,
                       maxlen: int = 2,
                       genesymbol: bool = True
                       ) -> None:
        """
        This function prints all the paths between two nodes in the network. It uses the `find_paths` method from the
        `Connections` class to find all the paths between the two nodes in the Network object. If no paths are found,
        it prints a warning message. If one of the selected nodes is not present in the network, it prints an error message.

        Args:
            - node1: A string representing the source node.
            - node2: A string representing the target node.
            - maxlen: An integer representing the maximum length of the paths to be searched for. Default is 2.
            - genesymbol: A boolean flag indicating whether to print the paths in genesymbol format. Default is True.

        Returns:
            - None
        """

        # check if node1 and node2 are in genesymbol format or uniprot format
        if self.check_gene_list_format([node1]):
            node1 = self.mapping_node_identifier(node1)[2]
        if self.check_gene_list_format([node2]):
            node2 = self.mapping_node_identifier(node2)[2]

        # Check if the nodes exist in the network
        if node1 not in self.nodes["Uniprot"].tolist() or node2 not in self.nodes["Uniprot"].tolist():
            print("Error: One or both of the selected nodes are not present in the network.")
            return
        connect = Connections(self.edges)
        paths = connect.find_paths(node1, node2, maxlen=maxlen)

        if not paths:
            print("Warning: No paths found between source: ", node1, " and target: ", node2)
            return

        if genesymbol:
            paths = translate_paths(paths)

        # Print all the paths
        for path in paths:
            print(path)

        return

    @_record_state_operation
    def remove_path(self, path: list[str]) -> None:
        """
        This function removes a path from the network. It takes a list of nodes representing the path and removes all
        the edges between the nodes in the path.

        Args:
            - path: A list of nodes representing the path to be removed. The nodes can be represented as strings or tuples.

        Returns:
            - None
        """
        # A path can mix resource aliases and already canonical identifiers.
        path = [
            self.mapping_node_identifier(node)[2]
            if self.check_gene_list_format([node]) else node
            for node in path
        ]

        # Iterate through the nodes in the path and remove the edges between them
        for i in range(0, len(path)):
            if i == len(path) - 1:
                break
            self.remove_edge(path[i], path[i + 1])
        return

    def _load_network_from_sif(self, sif_file) -> None:
        """
        Load a network object from a SIF (Simple Interaction Format) file.

        Args:
            - sif_file: A string representing the path to the SIF file.

        Returns:
            None
        """
        interactions = []
        node_set = set()

        def determine_effect(interaction_type):
            """
            Determine the effect based on the interaction type.

            Args:
            - interaction_type: A string representing the type of interaction.

            Returns:
            - A string representing the effect of the interaction. If the interaction type is not recognized, it returns "undefined".
            """
            effect_types = {
                "1": "stimulation",
                "activate": "stimulation",
                "stimulate": "stimulation",
                "phosphorylate": "undefined",
                "stimulation": "stimulation",
                "->": "stimulation",
                "-|": "inhibition",
                "-1": "inhibition",
                "inhibit": "inhibition",
                "block": "inhibition",
                "inhibition": "inhibition",
                "form_complex": "form complex",
                "form-complex": "form complex",
                "complex_formation": "form complex",
                "bimodal": "bimodal",
                "both": "bimodal"
            }
            return effect_types.get(interaction_type, "undefined")

        reference_prefix = "# Reference PMID:"
        # Exports write "None"/"nan" for edges without references.
        missing_references = {None, "", "None", "nan", "NaN", "<NA>"}
        provenance_prefix = "# NeKo provenance:"
        pending_references = None
        pending_provenance = None
        with open(sif_file, "r") as f:
            for line in f:
                if line.startswith(provenance_prefix):
                    import json
                    pending_provenance = json.loads(line[len(provenance_prefix):])
                    _history.validate_provenance(pending_provenance)
                    continue
                if line.startswith(reference_prefix):
                    # NeKo exports one reference comment before each edge.
                    # Keep it local to that edge, including when a malformed
                    # interaction is skipped below.
                    pending_references = line[len(reference_prefix):].strip()
                    continue
                if line.startswith('#'):
                    continue
                interaction = line.strip().split()
                if not interaction:
                    continue
                references = pending_references
                if references in missing_references:
                    references = "SIF file"
                pending_references = None
                imported_provenance = pending_provenance
                pending_provenance = None
                if len(interaction) < 3:
                    continue  # Skip malformed lines without leaking references.

                effect = determine_effect(interaction[1])

                interactions.append({
                    "source": self.mapping_node_identifier(interaction[0])[2] if self.check_gene_list_format(
                        [interaction[0]]) else interaction[0],
                    "target": self.mapping_node_identifier(interaction[2])[2] if self.check_gene_list_format(
                        [interaction[2]]) else interaction[2],
                    "Type": interaction[3] if len(interaction) > 3 else None,
                    "Effect": effect,
                    "References": references
                })
                interactions[-1]["Provenance"] = imported_provenance or _history.provenance(interactions[-1], "import")
                node_set.update([interaction[0], interaction[2]])

        # Create or update the edges DataFrame
        df_edge = pd.DataFrame(interactions)
        self.edges = pd.concat([self.edges, df_edge], ignore_index=True)

        # Update the nodes list
        nodes = list(node_set)
        for node in nodes:
            self.add_node(node, from_sif=True)

        self.edges = consolidate_edges(self.edges)
        self.sync_edges_from_df()

        return

    def _add_paths_to_edge_list(self, paths, reason=None) -> None:
        """
        This method adds paths to the edge list of the network. A path is a sequence of nodes where each node is
        connected to the next node in the sequence. The function checks if there is an interaction between each pair
        of nodes in the path in the resources' database. If an interaction exists, it is added to the edge list of
        the network.

        Args:
            - paths: A list of paths, where each path is a sequence of nodes. A node can be a string or a tuple.

        Returns:
            - None
        """
        existing_edges = set(self.edges[["source", "target"]].itertuples(
            index=False,
            name=None,
        ))
        interactions = []

        for path in paths:
            if isinstance(path, (str)):
                path = [path]

            for source, target in zip(path, path[1:]):
                edge_key = (source, target)
                if edge_key in existing_edges:
                    _history.inclusion(self, source, target,
                                       reason or {"kind": "selected_path", "path": list(path)})
                    continue

                interaction = self._connect.find_interactions(source, target)
                if not interaction.empty:
                    interactions.append(interaction)
                    _history.inclusion(self, source, target,
                                       reason or {"kind": "selected_path", "path": list(path)})
                    existing_edges.add(edge_key)

        if interactions:
            self._add_resource_interactions(
                pd.concat(interactions, ignore_index=True),
            )

        # Remove duplicate edges from the edge list
        self.edges = _history.unique_edges(self.edges)

        return

    def _add_cascade_to_edge_list(self, cascades) -> None:
        """
        This function adds cascades to the edge list of the network. A cascade is a sequence of nodes where each node is
        connected to the next node in the sequence. The function checks if there is an interaction between each pair of nodes
        in the cascade in the resources' database. If an interaction exists, it is added to the edge list of the network.

        Args:
            - cascades: A list of cascades, where each cascade is a sequence of nodes.

        Returns:
            - None
        """
        interactions = []

        for cascade in cascades:
            interaction_in = self._connect.find_interactions(
                cascade[0],
                cascade[1],
            )
            if interaction_in.empty:
                print("Empty interaction for node ", cascade[0], " and ", cascade[1])
            else:
                interactions.append(interaction_in)
                _history.inclusion(self, cascade[0], cascade[1], {"kind": "upstream_cascade", "edge": list(cascade)})

        if interactions:
            self._add_resource_interactions(
                pd.concat(interactions, ignore_index=True),
            )
        self.edges = _history.unique_edges(self.edges)

        return

    @_record_state_operation
    def connect_nodes(self, only_signed: bool = False, consensus_only: bool = False, *, loops: bool = False) -> None:
        """
        Connect current nodes, adding resource self-loops only if loops=True.

        Existing self-loops are retained when loops=False.
        """
        from .strategies import connect_nodes
        return connect_nodes(self, only_signed=only_signed, consensus_only=consensus_only, loops=loops)

    @_record_state_operation
    def connect_subgroup(self, group, maxlen: int = 1, only_signed: bool = False, consensus: bool = False) -> None:
        """
        Delegates to strategies.connect_subgroup.
        """
        from .strategies import connect_subgroup
        return connect_subgroup(self, group, maxlen=maxlen, only_signed=only_signed, consensus=consensus)

    @_record_state_operation
    def connect_component(self, comp_A, comp_B, maxlen: int = 2, mode: Literal['OUT', 'IN', 'ALL'] = 'OUT', only_signed: bool = False, consensus: bool = False) -> None:
        """
        Delegates to strategies.connect_component.
        """
        from .strategies import connect_component
        return connect_component(self, comp_A, comp_B, maxlen=maxlen, mode=mode, only_signed=only_signed, consensus=consensus)

    @_record_state_operation
    def connect_to_upstream_nodes(self, nodes_to_connect=None, depth: int = 1, rank: int = 1, only_signed: bool = True, consensus: bool = False) -> None:
        """
        Delegates to strategies.connect_to_upstream_nodes.
        """
        from .strategies import connect_to_upstream_nodes
        return connect_to_upstream_nodes(self, nodes_to_connect=nodes_to_connect, depth=depth, rank=rank, only_signed=only_signed, consensus=consensus)

    @_record_state_operation
    def connect_genes_to_phenotype(
            self,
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
        Connect this network to genes associated with a GO term.

        The GO accession is authoritative. Exact human annotations are used
        by default; ``include_descendants`` enables annotations propagated
        from more specific terms. When ``compress`` is true, connected GO
        genes are replaced by a node carrying the canonical GO term label.

        Args:
            phenotype: Optional backward-compatible phenotype alias.
            id_accession: GO accession such as ``GO:0062043``.
            sub_genes: Optional subset of network genes to connect from.
            maxlen: Maximum path length in the interaction resource.
            only_signed: Restrict paths to signed interactions.
            compress: Collapse connected GO genes into one phenotype node.
            taxon_id: NCBI taxonomy ID or ``NCBITaxon:`` CURIE.
            include_descendants: Include associations to descendant GO terms.
            exclude_automatic_assertions: Exclude ``ECO:0000501`` records.
        """
        from .strategies import connect_genes_to_phenotype
        return connect_genes_to_phenotype(
            self,
            phenotype=phenotype,
            id_accession=id_accession,
            sub_genes=sub_genes,
            maxlen=maxlen,
            only_signed=only_signed,
            compress=compress,
            taxon_id=taxon_id,
            include_descendants=include_descendants,
            exclude_automatic_assertions=exclude_automatic_assertions,
        )

    @_record_state_operation
    def connect_network_radially(self, max_len: int = 1, direction: Literal['OUT', 'IN', None] = None, loops: bool = False, consensus: bool = False, only_signed: bool = True) -> None:
        """
        Delegates to strategies.connect_network_radially.
        """
        from .strategies import connect_network_radially
        return connect_network_radially(self, max_len=max_len, direction=direction, loops=loops, consensus=consensus, only_signed=only_signed)

    @_record_state_operation
    def connect_as_atopo(self, strategy: Literal['radial', 'complete', None] = None, max_len: int = 1, loops: bool = False, outputs=None, only_signed: bool = True, consensus: bool = False) -> None:
        """
        Delegates to strategies.connect_as_atopo.
        """
        from .strategies import connect_as_atopo
        return connect_as_atopo(self, strategy=strategy, max_len=max_len, loops=loops, outputs=outputs, only_signed=only_signed, consensus=consensus)

    @_record_state_operation
    def complete_connection(self,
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
                            ) -> None:
        """
        Complete seed connections, optionally adding resource self-loops.
        """
        from .strategies import complete_connection
        return complete_connection(
            self,
            maxlen=maxlen,
            algorithm=algorithm,
            minimal=minimal,
            only_signed=only_signed,
            consensus=consensus,
            connect_with_bias=connect_with_bias,
            path_policy=path_policy,
            reuse_policy=reuse_policy,
            loops=loops,
            _warning_stacklevel=5,
        )

    @_record_state_operation
    def remove_undefined_interactions(self):
        """
        This function removes all undefined interactions from the network.

        Args:
            - None

        Returns:
            - None
        """
        self.edges = self.edges[self.edges['Effect'] != 'undefined']

    @_record_state_operation
    def remove_bimodal_interactions(self):
        """
        Removes all bimodal interactions from the network.
        """
        self.edges = self.edges[self.edges['Effect'] != 'bimodal']

    def convert_edgelist_into_genesymbol(self) -> pd.DataFrame:
        """
        This function generates a new edges dataframe with the source and target identifiers translated (if possible)
        in Genesymbol format.

        The network's node table is the primary mapping source so custom nodes
        such as phenotypes are retained. Identifiers unknown to both the node
        table and the biological mapper are preserved rather than replaced by
        null values.

        Args:
             - None

        Returns:
            - A pandas DataFrame containing the edges with the source and target identifiers translated into Genesymbol
                format.
        """

        uniprot_to_genesymbol = {}
        genesymbols = set()

        for _, node in self.nodes.iterrows():
            genesymbol = node.get("Genesymbol")
            uniprot = node.get("Uniprot")

            if pd.notna(genesymbol):
                genesymbols.add(genesymbol)

            if pd.isna(uniprot) or pd.isna(genesymbol):
                continue

            existing = uniprot_to_genesymbol.get(uniprot)
            if existing is not None and existing != genesymbol:
                raise ValueError(
                    f"Network identifier {uniprot!r} has multiple gene-symbol "
                    f"labels: {existing!r} and {genesymbol!r}."
                )
            uniprot_to_genesymbol[uniprot] = genesymbol

        ambiguous = {
            identifier: label
            for identifier, label in uniprot_to_genesymbol.items()
            if identifier in genesymbols and identifier != label
        }
        if ambiguous:
            detail = ", ".join(
                f"{identifier!r} -> {label!r}"
                for identifier, label in ambiguous.items()
            )
            raise ValueError(
                "Network identifiers are ambiguous between the Uniprot and "
                f"Genesymbol columns ({detail})."
            )

        def convert_identifier(identifier):
            if pd.isna(identifier):
                return identifier
            if identifier in uniprot_to_genesymbol:
                return uniprot_to_genesymbol[identifier]
            if identifier in genesymbols:
                return identifier

            identifiers = self.mapping_node_identifier(identifier)
            return identifiers[0] or identifiers[1] or identifier

        gs_edges = self.edges.copy()

        gs_edges["source"] = gs_edges["source"].apply(convert_identifier)
        gs_edges["target"] = gs_edges["target"].apply(convert_identifier)

        return gs_edges

    def _build_state(self, metadata: Optional[dict], parent_id: Optional[int]) -> NetworkState:
        metadata = copy.deepcopy(metadata or {})
        metadata["database_name"] = self.database_name
        metadata["initial_nodes"] = copy.deepcopy(self.initial_nodes)
        parent = self._states.get(parent_id)
        context = self._transition_context or {"operations": [], "reasons": []}
        before_nodes = parent.nodes if parent else self.nodes.iloc[:0]
        before_edges = parent.edges if parent else self.edges.iloc[:0]
        transition = {
            "parent_state_id": parent_id,
            "nodes": _history.delta(before_nodes, self.nodes, ["Uniprot", "Genesymbol"]),
            "edges": _history.delta(before_edges, self.edges, ["source", "target"]),
            "operations": copy.deepcopy(context["operations"]),
            "inclusion_reasons": copy.deepcopy(context["reasons"]),
            "explanation_status": "recorded" if context["operations"] or metadata.get("method") else "unavailable",
            "limitations": [],
        }
        if metadata.get("method") and not transition["operations"]:
            transition["operations"].append({"method": metadata["method"],
                                              "parameters": metadata.get("parameters", {})})
        if metadata.get("manual_changes"):
            for change in metadata["manual_changes"]:
                transition["inclusion_reasons"].append({
                    "source": change["source"], "target": change["target"],
                    "kind": "manual_edit", "edit": copy.deepcopy(change["after"]["Provenance"]["edits"][-1]),
                    "operation_indices": [0],
                })
        if transition["explanation_status"] == "unavailable":
            transition["limitations"].append("No construction trace is available; the exact snapshot difference is retained.")
        if context.get("untracked_changes") or metadata.get("untracked_changes"):
            transition["explanation_status"] = "partial"
            transition["limitations"].append("The working network already differed from its current snapshot before this operation.")
        explained = {(r["source"], r["target"]) for r in transition["inclusion_reasons"]}
        explained.update((r["source"], r["target"]) for r in metadata.get("manual_changes", []))
        for edge in transition["edges"]["added"]:
            if (edge["source"], edge["target"]) not in explained:
                transition["inclusion_reasons"].append({
                    "source": edge["source"], "target": edge["target"], "kind": "unavailable",
                    "explanation": "The inclusion reason was not recorded (import, legacy, or untracked edit).",
                })
                transition["explanation_status"] = "partial"
        metadata["transition"] = transition
        state = NetworkState(
            nodes=self.nodes,
            edges=self.edges,
            metadata=metadata,
            state_id=self._state_counter,
            parent_ids=[parent_id] if parent_id is not None else [],
        )
        return state

    def save_state(self, metadata: Optional[dict] = None) -> int:
        """Persist the current network snapshot and return its state id."""

        parent_id = self._current_state_id
        state = self._build_state(metadata, parent_id)
        state_id = state.state_id
        self._states[state_id] = state
        self._state_metadata[state_id] = state.metadata
        self._state_log.append(state_id)

        if parent_id is None:
            self._root_state_id = state_id
        else:
            parent_state = self._states[parent_id]
            parent_state.add_child(state_id)

        self._current_state_id = state_id
        self._state_counter += 1
        self._enforce_max_history()
        return state_id

    def _get_state(self, state_id: int) -> NetworkState:
        try:
            return self._states[state_id]
        except KeyError as exc:
            raise ValueError(f"Unknown state id: {state_id}") from exc

    def _resolve_state_id(self, identifier: int) -> int:
        if identifier in self._states:
            return identifier
        if isinstance(identifier, int) and 0 <= identifier < len(self._state_log):
            return self._state_log[identifier]
        raise ValueError(f"Unknown state identifier: {identifier}")

    def set_max_history(self, max_states: Optional[int]) -> None:
        """Set the maximum number of stored history states (None disables pruning)."""

        if max_states is None:
            self._max_history = None
        else:
            max_states = int(max_states)
            if max_states < 2:
                max_states = 2
            self._max_history = max_states
        self._enforce_max_history()

    def _enforce_max_history(self) -> None:
        if self._max_history is None:
            return
        idx = 0
        protected = {self._root_state_id, self._current_state_id}
        while len(self._state_log) > self._max_history and idx < len(self._state_log):
            candidate = self._state_log[idx]
            if candidate in protected:
                idx += 1
                continue
            state = self._states.get(candidate)
            if state is None:
                self._state_log = [sid for sid in self._state_log if sid != candidate]
                idx = 0
                continue
            for child_id in list(state.children_ids):
                child = self._states.get(child_id)
                if child:
                    child.parent_ids = [pid for pid in child.parent_ids if pid != candidate]
                    for parent_id in state.parent_ids:
                        if parent_id not in child.parent_ids:
                            child.parent_ids.append(parent_id)
                        parent_state = self._states.get(parent_id)
                        if parent_state and child_id not in parent_state.children_ids:
                            parent_state.children_ids.append(child_id)
            for child_id in state.children_ids:
                child = self._states.get(child_id)
                if child:
                    child.metadata.setdefault("ancestry_gaps", []).extend(
                        [candidate, *state.metadata.get("ancestry_gaps", [])])
            state.children_ids = []
            for parent_id in state.parent_ids:
                parent = self._states.get(parent_id)
                if parent:
                    parent.children_ids = [c for c in parent.children_ids if c != candidate]
            self._states.pop(candidate, None)
            self._pruned_state_ids.append(candidate)
            self._state_metadata.pop(candidate, None)
            self._state_log = [sid for sid in self._state_log if sid != candidate]
            idx = 0

    def set_history_tracking(self, enabled: bool) -> None:
        """Globally enable or disable automatic state capture."""

        self._history_enabled = bool(enabled)

    @contextmanager
    def suspend_history(self):
        """Temporarily suspend automatic state capture within the context."""

        previous = self._history_enabled
        self._history_enabled = False
        try:
            yield
        finally:
            self._history_enabled = previous

    def checkout(self, state_id: int) -> None:
        """Restore the network to a previously saved state."""

        state = self._get_state(state_id)
        self.nodes = _history.copy_frame(state.nodes)
        self.edges = _history.copy_frame(state.edges)
        self.initial_nodes = copy.deepcopy(state.metadata.get("initial_nodes", self.initial_nodes))
        self._database_name = state.metadata.get("database_name", self.database_name)
        self._current_state_id = state_id
        self.sync_nodes_from_df()
        self.sync_edges_from_df()

    def restore_state(self, state_id: Optional[int] = None) -> None:
        """Backward compatible wrapper around :meth:`checkout`."""

        target = state_id if state_id is not None else self._current_state_id
        if target is None:
            raise ValueError("No saved states to restore.")
        self.checkout(self._resolve_state_id(target))

    def undo(self) -> None:
        """Move to the parent state if available."""

        if self._current_state_id is None:
            return
        parents = self._get_state(self._current_state_id).parent_ids
        if not parents:
            return
        self.checkout(parents[-1])

    def redo(self, state_id: Optional[int] = None) -> None:
        """Move to a child state. If more than one child exists, a specific state id is required."""

        if self._current_state_id is None:
            return
        children = self._get_state(self._current_state_id).children_ids
        if not children:
            return
        target = state_id
        if target is None:
            if len(children) != 1:
                raise ValueError("Multiple branches available; specify a target state id.")
            target = children[0]
        elif target not in children:
            raise ValueError(f"State {target} is not a child of {self._current_state_id}.")
        self.checkout(target)

    def compare_states(self, state_a: int, state_b: int) -> dict:
        """Compare two states identified by their ids."""

        resolved_a = self._resolve_state_id(state_a)
        resolved_b = self._resolve_state_id(state_b)
        state1 = self._get_state(resolved_a)
        state2 = self._get_state(resolved_b)
        nodes1 = self._state_node_labels(state1)
        nodes2 = self._state_node_labels(state2)
        edges1 = self._state_edge_signatures(state1)
        edges2 = self._state_edge_signatures(state2)
        diff = {
            "added_nodes": list(nodes2 - nodes1),
            "removed_nodes": list(nodes1 - nodes2),
            "added_edges": list(edges2 - edges1),
            "removed_edges": list(edges1 - edges2),
            "node_changes": _history.delta(state1.nodes, state2.nodes, ["Uniprot", "Genesymbol"]),
            "edge_changes": _history.delta(state1.edges, state2.edges, ["source", "target"]),
        }
        return diff

    def _prepare_history_metadata(self, method_name: str, args, kwargs) -> dict:
        return {
            "method": method_name,
            "args": [self._serialize_history_value(arg) for arg in args],
            "kwargs": {key: self._serialize_history_value(val) for key, val in kwargs.items()},
        }

    def _serialize_history_value(self, value) -> str:
        if isinstance(value, str):
            if value in PATH_POLICIES | REUSE_POLICIES | {"bfs", "dfs"}:
                return value
            label = self._node_display_label(value)
            return label if label is not None else value
        if isinstance(value, (list, tuple, set)):
            return "[" + ", ".join(self._serialize_history_value(v) for v in value) + "]"
        if isinstance(value, dict):
            return "{" + ", ".join(f"{k}={self._serialize_history_value(v)}" for k, v in value.items()) + "}"
        return _truncate_repr(value)

    def _state_node_labels(self, state: NetworkState) -> set[str]:
        nodes = state.nodes
        labels: set[str] = set()
        if nodes.empty:
            return labels
        genes = nodes.get("Genesymbol")
        uniprots = nodes.get("Uniprot")
        if genes is not None:
            genes = genes.fillna("")
        if uniprots is not None:
            uniprots = uniprots.fillna("")
        for idx in range(len(nodes)):
            label = ""
            if genes is not None:
                label = str(genes.iloc[idx]) if genes.iloc[idx] else ""
            if (not label) and uniprots is not None:
                label = str(uniprots.iloc[idx]) if uniprots.iloc[idx] else ""
            if not label:
                label = str(nodes.index[idx]) if nodes.index is not None else ""
            if label:
                labels.add(label)
        return labels

    def _node_display_label(self, identifier):
        if pd.isna(identifier):
            return identifier

        matching_nodes = self.nodes[
            (self.nodes["Genesymbol"] == identifier)
            | (self.nodes["Uniprot"] == identifier)
        ]
        if not matching_nodes.empty:
            node = matching_nodes.iloc[0]
            for candidate in (node["Genesymbol"], node["Uniprot"]):
                if pd.notna(candidate) and candidate:
                    return candidate
            return identifier

        identifiers = self.mapping_node_identifier(identifier)
        for candidate in (identifiers[1], identifiers[0], identifiers[2], identifier):
            if candidate:
                return candidate
        return identifier

    def _state_edge_signatures(self, state: NetworkState) -> set[tuple]:
        edges = state.edges
        if edges.empty:
            return set()
        converted = edges[["source", "target", "Type", "Effect", "References"]].copy()
        labels = {row["Uniprot"]: row["Genesymbol"] for _, row in state.nodes.iterrows()
                  if pd.notna(row["Uniprot"]) and pd.notna(row["Genesymbol"])}
        if "source" in converted.columns:
            converted["source"] = converted["source"].map(lambda value: labels.get(value, value))
        if "target" in converted.columns:
            converted["target"] = converted["target"].map(lambda value: labels.get(value, value))
        return {tuple(row.values()) for row in _history.records(converted)}

    def list_states(self, *, offset=0, limit=None, detail="full") -> list:
        """Return a creation-ordered page; defaults preserve the full listing.

        Summary metadata includes labels, explanation status and change counts,
        without copying evidence, parameters or inclusion explanations.
        """
        if type(offset) is not int or offset < 0:
            raise ValueError("offset must be a non-negative integer.")
        if limit is not None and (type(limit) is not int or limit < 0):
            raise ValueError("limit must be None or a non-negative integer.")
        if detail not in ("full", "summary"):
            raise ValueError("detail must be 'full' or 'summary'.")
        stop = None if limit is None else offset + limit
        result = []
        for state_id in self._state_log[offset:stop]:
            metadata = self._state_metadata.get(state_id, {})
            if detail == "summary":
                transition = metadata.get("transition", {})
                metadata = {
                    "method": metadata.get("method"),
                    "label": metadata.get("label"),
                    "ancestry_gaps": list(metadata.get("ancestry_gaps", [])),
                    "transition": {
                        "explanation_status": transition.get("explanation_status", "unavailable"),
                        "counts": {
                            table: {kind: len(transition.get(table, {}).get(kind, []))
                                    for kind in ("added", "removed", "changed")}
                            if table in transition else None
                            for table in ("nodes", "edges")
                        },
                    },
                }
            entry = {
                "id": state_id, "metadata": copy.deepcopy(metadata),
                "parent_ids": list(self._states[state_id].parent_ids),
                "children_ids": list(self._states[state_id].children_ids),
                "current": state_id == self.current_state_id,
            }
            if detail == "full":
                entry["pruned_state_ids"] = list(self._pruned_state_ids)
            result.append(entry)
        return result

    def describe_history(self) -> None:
        """Pretty-print the branching history tree."""

        if not self._states:
            print("<no states recorded>")
            return

        def _label(state: NetworkState) -> str:
            meta = state.metadata or {}
            label = meta.get("label") or meta.get("description")
            if label:
                return str(label)
            meta = {key: value for key, value in meta.items() if key not in _history.INTERNAL_METADATA_KEYS}
            if meta:
                return str(meta)
            return ""

        def _walk(state_id: int, depth: int) -> None:
            state = self._get_state(state_id)
            indent = "  " * depth
            label = _label(state)
            suffix = f" - {label}" if label else ""
            print(f"{indent}State {state_id}{suffix}")
            for child_id in state.children_ids:
                _walk(child_id, depth + 1)

        _walk(self._root_state_id, 0)

    def describe_states(self) -> None:
        """Backward compatible alias for :meth:`describe_history`."""

        self.describe_history()

    @property
    def current_state_id(self) -> Optional[int]:
        return self._current_state_id

    @property
    def state_count(self) -> int:
        """Number of retained states, without materializing their metadata."""
        return len(self._state_log)

    @property
    def root_state_id(self) -> Optional[int]:
        return self._root_state_id

    def history_graph(self):
        """Return a networkx DiGraph representing the state transitions."""

        from .._visual.history import build_history_graph

        return build_history_graph(self)

    def history_digraph(self, include_metadata: bool = True):
        """Return a Graphviz digraph for the history."""

        from .._visual.history import history_digraph

        return history_digraph(self, include_metadata=include_metadata)

    def history_html(self, include_metadata: bool = True, div_class: str = "neko-history-graph") -> str:
        """Return an HTML snippet embedding the history graph."""

        from .._visual.history import history_html

        return history_html(self, include_metadata=include_metadata, div_class=div_class)

    def check_sign(self, edge, consensus_only=False):
        return check_sign(edge, consensus_only)

    def check_gene_list_format(self, genes):
        genes = list(genes)
        attrs = getattr(getattr(self, 'resources', None), 'attrs', {})
        labels = attrs.get('node_labels', {})
        aliases = attrs.get('node_aliases', {})
        if labels or aliases:
            # Protein services cannot classify resource-specific site aliases.
            genes = [
                node for node in genes
                if node not in labels and node not in aliases
            ]
            if not genes:
                return True
        return check_gene_list_format(genes)

    def mapping_node_identifier(self, node):
        # Adapters can supply stable identities and aliases (including site
        # states) without teaching protein services about non-protein nodes.
        attrs = getattr(getattr(self, 'resources', None), 'attrs', {})
        labels = attrs.get('node_labels', {})
        aliases = attrs.get('node_aliases', {})
        normalized = normalize_phosphosite_identifier(node)
        canonical = aliases.get(node, aliases.get(normalized, normalized or node))
        if canonical in labels:
            return [None, labels[canonical], canonical]
        return mapping_node_identifier(node)

    def dfs_algorithm(self,
                      node1: str,
                      node2: str,
                      maxlen: int,
                      only_signed: bool,
                      consensus: bool,
                      connect_with_bias: bool,
                      ) -> None:
        """
        Delegates to graph_traversal.dfs_algorithm.
        """
        _dfs_algorithm(
            find_paths_func=self._connect.find_paths,
            node1=node1,
            node2=node2,
            maxlen=maxlen,
            only_signed=only_signed,
            consensus=consensus,
            connect_with_bias=connect_with_bias,
            add_paths_func=self._add_paths_to_edge_list,
            connect_nodes_func=self.connect_nodes,
        )

    def bfs_algorithm(self,
                      node1: str,
                      node2: str,
                      maxlen: int,
                      only_signed: bool,
                      consensus: bool,
                      connect_with_bias: bool,
                      ) -> None:
        """
        Delegates to graph_traversal.bfs_algorithm.
        """
        _bfs_algorithm(
            bfs_func=self._connect.bfs,
            node1=node1,
            node2=node2,
            maxlen=maxlen,
            only_signed=only_signed,
            consensus=consensus,
            connect_with_bias=connect_with_bias,
            add_paths_func=self._add_paths_to_edge_list,
            connect_nodes_func=self.connect_nodes,
        )
