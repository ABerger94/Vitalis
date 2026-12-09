"""Graph traversal and graph-derived properties."""

from __future__ import annotations

from uuid import UUID

import networkx as nx

from vitalis.graph.registry import LivingSystemsGraph


def neighbors(
    graph: LivingSystemsGraph, entity_id: UUID, relationship_types: set[str] | None = None
) -> set[UUID]:
    g = graph.to_networkx(relationship_types)
    return set(g.successors(entity_id)) | set(g.predecessors(entity_id))


def downstream(
    graph: LivingSystemsGraph, entity_id: UUID, relationship_types: set[str] | None = None
) -> set[UUID]:
    """Every entity reachable from ``entity_id`` following relationship direction."""
    return set(nx.descendants(graph.to_networkx(relationship_types), entity_id))


def dependencies(
    graph: LivingSystemsGraph, entity_id: UUID, relationship_types: set[str] | None = None
) -> set[UUID]:
    """Every entity from which ``entity_id`` is reachable (its upstream dependencies)."""
    return set(nx.ancestors(graph.to_networkx(relationship_types), entity_id))


def find_cycles(
    graph: LivingSystemsGraph, relationship_types: set[str] | None = None
) -> list[list[UUID]]:
    """Directed cycles, excluding the trivial 2-cycles created by undirected edges."""
    g = nx.DiGraph()
    for r in graph.relationships:
        if relationship_types is not None and r.relationship_type not in relationship_types:
            continue
        if r.direction == "directed":
            g.add_edge(r.source_entity_id, r.target_entity_id)
    return [list(c) for c in nx.simple_cycles(g)]


def connected_components(graph: LivingSystemsGraph) -> list[set[UUID]]:
    g = graph.to_networkx()
    return sorted((set(c) for c in nx.weakly_connected_components(g)), key=len, reverse=True)


def clusters(graph: LivingSystemsGraph) -> list[set[UUID]]:
    """Community structure (greedy modularity) of the undirected projection."""
    g = nx.Graph(graph.to_networkx())
    if g.number_of_edges() == 0:
        return [{n} for n in g.nodes]
    return [set(c) for c in nx.algorithms.community.greedy_modularity_communities(g)]


def degree_centrality(graph: LivingSystemsGraph) -> dict[UUID, float]:
    g = nx.Graph(graph.to_networkx())
    return dict(nx.degree_centrality(g)) if len(g) > 1 else dict.fromkeys(g.nodes, 0.0)
