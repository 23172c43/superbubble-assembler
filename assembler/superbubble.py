"""Superbubble detection (FIND-EXIT, SUPER-BUBBLES) and resolution (RESOLVE)."""

from __future__ import annotations

from collections import defaultdict, deque
from dataclasses import dataclass
from typing import Mapping

from assembler.graph import UnitigGraph


@dataclass(frozen=True)
class Superbubble:
    """A minimal superbubble <entrance, exit> with its vertex set."""

    entrance: int
    exit: int
    interior: frozenset[int]
    nodes: frozenset[int]


def _extract_adj(
    graph: UnitigGraph | Mapping[int, set[int] | list[int] | tuple[int, ...]],
) -> tuple[dict[int, set[int]], dict[int, set[int]], list[int]]:
    """Normalize a UnitigGraph or adjacency mapping into (adj, radj, sorted_nodes)."""
    if isinstance(graph, UnitigGraph):
        nodes = sorted(graph.unitigs.keys())
        adj: dict[int, set[int]] = {u: set(graph.succs(u)) for u in nodes}
        radj: dict[int, set[int]] = {u: set(graph.preds(u)) for u in nodes}
        return adj, radj, nodes

    node_set: set[int] = set(graph.keys())
    for nbrs in graph.values():
        node_set.update(nbrs)
    nodes = sorted(node_set)
    adj = {u: set(graph.get(u, ())) for u in nodes}
    radj = {u: set() for u in nodes}
    for u, nbrs in adj.items():
        for v in nbrs:
            radj[v].add(u)
    return adj, radj, nodes


def find_exit(
    adj: Mapping[int, set[int]],
    radj: Mapping[int, set[int]],
    s: int,
) -> tuple[int, frozenset[int]] | None:
    """FIND-EXIT(s): Onodera et al. (2013) superbubble exit finder from entrance `s`.

    Returns `(t, U)` if `(s, t)` is a minimal superbubble with vertex set `U`, else `None`.
    """
    if not adj.get(s):
        return None

    seen_in: dict[int, int] = defaultdict(int)
    visited: set[int] = set()
    waiting: set[int] = set()
    queue: deque[int] = deque([s])

    while queue:
        u = queue.popleft()
        if u in visited:
            return None
        visited.add(u)

        outs = adj.get(u, ())
        if not outs:
            # Dead-end reachable from s cannot reach a closing exit t
            return None

        for v in outs:
            if v == s or v in visited:
                # Cycle within candidate subgraph
                return None
            seen_in[v] += 1
            if seen_in[v] == len(radj.get(v, ())):
                waiting.discard(v)
                queue.append(v)
            else:
                waiting.add(v)

        if len(queue) == 1 and not waiting:
            t = queue[0]
            t_outs = adj.get(t, ())
            # G[U] must remain acyclic: t cannot have an edge back into visited or itself
            if t in t_outs or any(w in visited for w in t_outs):
                return None
            return t, frozenset(visited | {t})

    return None


def find_superbubbles(
    graph: UnitigGraph | Mapping[int, set[int] | list[int] | tuple[int, ...]],
    include_trivial: bool = False,
) -> list[Superbubble]:
    """SUPER-BUBBLES: Detect all minimal superbubbles in a directed graph."""
    adj, radj, nodes = _extract_adj(graph)
    results: list[Superbubble] = []

    for s in nodes:
        if not include_trivial and len(adj.get(s, ())) < 2:
            continue
        found = find_exit(adj, radj, s)
        if found is None:
            continue
        t, u_set = found
        if not include_trivial and len(u_set) <= 2:
            continue
        interior = frozenset(u_set - {s, t})
        results.append(Superbubble(entrance=s, exit=t, interior=interior, nodes=u_set))

    return results


def _best_dag_path(ug: UnitigGraph, sb: Superbubble) -> list[int] | None:
    """Find the best-supported path from sb.entrance to sb.exit inside G[sb.nodes]."""
    sub_nodes = sb.nodes
    indeg: dict[int, int] = {u: 0 for u in sub_nodes}
    sub_adj: dict[int, list[int]] = {u: [] for u in sub_nodes}
    for u in sub_nodes:
        for v in ug.succs(u):
            if v in sub_nodes:
                sub_adj[u].append(v)
                indeg[v] += 1

    # Topological sort (Kahn's algorithm)
    q: deque[int] = deque([u for u in sub_nodes if indeg[u] == 0])
    topo: list[int] = []
    while q:
        u = q.popleft()
        topo.append(u)
        for v in sorted(sub_adj[u]):
            indeg[v] -= 1
            if indeg[v] == 0:
                q.append(v)

    if len(topo) != len(sub_nodes):
        return None

    # Score = (bottleneck_interior_cov, total_interior_weight, -node_count)
    s, t = sb.entrance, sb.exit
    best_score: dict[int, tuple[float, int, int]] = {}
    parent: dict[int, int | None] = {s: None}
    best_score[s] = (float("inf"), 0, 0)

    for u in topo:
        if u not in best_score:
            continue
        b_cov, tot_w, neg_len = best_score[u]
        for v in sub_adj[u]:
            if v == t:
                cand = (b_cov, tot_w, neg_len - 1)
            else:
                v_ut = ug.unitigs[v]
                cand = (min(b_cov, v_ut.cov), tot_w + v_ut.total_weight, neg_len - 1)
            if v not in best_score or cand > best_score[v]:
                best_score[v] = cand
                parent[v] = u

    if t not in parent:
        return None

    path: list[int] = []
    cur: int | None = t
    while cur is not None:
        path.append(cur)
        cur = parent[cur]
    path.reverse()
    return path


def resolve_superbubble(ug: UnitigGraph, sb: Superbubble) -> bool:
    """RESOLVE: Collapse a superbubble onto its strongest path from entrance to exit."""
    if not sb.nodes.issubset(ug.unitigs.keys()):
        return False

    best_path = _best_dag_path(ug, sb)
    if not best_path or len(best_path) < 2:
        return False

    kept_set = set(best_path)
    kept_edges = {(best_path[i], best_path[i + 1]) for i in range(len(best_path) - 1)}
    removed_interior = [u for u in sb.interior if u not in kept_set]

    # Absorb removed interior coverage onto kept interior nodes
    kept_interior = [u for u in best_path[1:-1]]
    if removed_interior and kept_interior:
        extra_cov = sum(ug.unitigs[u].cov for u in removed_interior)
        bonus = int(round(extra_cov))
        if bonus > 0:
            for u in kept_interior:
                ut = ug.unitigs[u]
                ut.kmer_counts = [c + bonus for c in ut.kmer_counts]

    # Remove alternative edges between kept nodes inside the superbubble (e.g. s -> t shortcut)
    for u in best_path[:-1]:
        for v in list(ug.succs(u)):
            if v in kept_set and (u, v) not in kept_edges:
                ug.remove_edge(u, v)

    # Remove all non-winning interior nodes
    for u in removed_interior:
        ug.remove_unitig(u)

    return True


def resolve_superbubbles(
    ug: UnitigGraph,
    max_nodes: int = 128,
    max_iters: int = 200,
) -> int:
    """Detect and iteratively resolve superbubbles innermost-first."""
    resolved = 0
    for _ in range(max_iters):
        sbs = [
            sb
            for sb in find_superbubbles(ug, include_trivial=False)
            if len(sb.nodes) <= max_nodes
        ]
        if not sbs:
            break
        # Pick smallest (innermost) superbubble first
        sbs.sort(key=lambda sb: (len(sb.nodes), sb.entrance, sb.exit))
        did_resolve = False
        for sb in sbs:
            if resolve_superbubble(ug, sb):
                resolved += 1
                did_resolve = True
                break
        if not did_resolve:
            break
    return resolved
