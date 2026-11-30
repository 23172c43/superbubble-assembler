"""Brute-force superbubble verifier (BRUTE-SUPERBUBBLES) and randomized property tests."""

from __future__ import annotations

import random
import unittest
from collections import deque
from typing import Mapping

from assembler.superbubble import find_superbubbles


def _forward_without_exit(adj: Mapping[int, set[int]], s: int, t: int) -> set[int]:
    """Return all vertices reachable from `s` along paths that do not continue past `t`."""
    seen: set[int] = {s}
    q: deque[int] = deque([s])
    while q:
        u = q.popleft()
        if u == t:
            continue
        for v in adj.get(u, ()):
            if v not in seen:
                seen.add(v)
                q.append(v)
    return seen


def _backward_without_entrance(radj: Mapping[int, set[int]], t: int, s: int) -> set[int]:
    """Return all vertices that can reach `t` along paths that do not continue past `s`."""
    seen: set[int] = {t}
    q: deque[int] = deque([t])
    while q:
        u = q.popleft()
        if u == s:
            continue
        for p in radj.get(u, ()):
            if p not in seen:
                seen.add(p)
                q.append(p)
    return seen


def _is_induced_dag(adj: Mapping[int, set[int]], nodes: set[int]) -> bool:
    """Return True iff the subgraph induced by `nodes` is acyclic."""
    indeg: dict[int, int] = {u: 0 for u in nodes}
    for u in nodes:
        for v in adj.get(u, ()):
            if v in nodes:
                indeg[v] += 1
    q: deque[int] = deque([u for u in nodes if indeg[u] == 0])
    visited = 0
    while q:
        u = q.popleft()
        visited += 1
        for v in adj.get(u, ()):
            if v in nodes:
                indeg[v] -= 1
                if indeg[v] == 0:
                    q.append(v)
    return visited == len(nodes)


def brute_superbubbles(
    graph: Mapping[int, set[int]],
    include_trivial: bool = False,
) -> set[tuple[int, int, frozenset[int]]]:
    """BRUTE-SUPERBUBBLES: Exact O(V^2 * (V + E)) definition-based superbubble finder."""
    nodes = sorted(set(graph.keys()) | {v for nbrs in graph.values() for v in nbrs})
    adj: dict[int, set[int]] = {u: set(graph.get(u, ())) for u in nodes}
    radj: dict[int, set[int]] = {u: set() for u in nodes}
    for u, nbrs in adj.items():
        for v in nbrs:
            radj[v].add(u)

    candidates: dict[tuple[int, int], frozenset[int]] = {}

    for s in nodes:
        for t in nodes:
            if s == t:
                continue
            fwd = _forward_without_exit(adj, s, t)
            if t not in fwd:
                continue  # Reachability fails
            bwd = _backward_without_entrance(radj, t, s)
            if fwd != bwd:
                continue  # Matching fails
            if not _is_induced_dag(adj, fwd):
                continue  # Acyclicity fails
            candidates[(s, t)] = frozenset(fwd)

    # Minimality: no v in U \ {s, t} forms a superbubble (s, v) or (v, t)
    minimal: set[tuple[int, int, frozenset[int]]] = set()
    for (s, t), u_set in candidates.items():
        if not include_trivial and len(u_set) <= 2:
            continue
        interior = u_set - {s, t}
        is_minimal = True
        for v in interior:
            if (s, v) in candidates or (v, t) in candidates:
                is_minimal = False
                break
        if is_minimal:
            minimal.add((s, t, u_set))

    return minimal


def _fast_set(graph: Mapping[int, set[int]], include_trivial: bool = False) -> set[tuple[int, int, frozenset[int]]]:
    return {
        (sb.entrance, sb.exit, sb.nodes)
        for sb in find_superbubbles(graph, include_trivial=include_trivial)
    }


class TestBruteSuperbubbles(unittest.TestCase):
    """Cross-check FIND-EXIT / SUPER-BUBBLES against BRUTE-SUPERBUBBLES."""

    def test_handcrafted_edge_cases(self) -> None:
        cases: list[tuple[str, dict[int, set[int]]]] = [
            ("simple_bubble", {0: {1, 2}, 1: {3}, 2: {3}, 3: set()}),
            (
                "nested_superbubble",
                {0: {1, 5}, 1: {2, 3}, 2: {4}, 3: {4}, 4: {6}, 5: {6}, 6: set()},
            ),
            (
                "serial_chain",
                {0: {1, 2}, 1: {3}, 2: {3}, 3: {4, 5}, 4: {6}, 5: {6}, 6: set()},
            ),
            (
                "external_cycle_t_to_c_to_s",
                {0: {1, 2}, 1: {3}, 2: {3}, 3: {4}, 4: {0}},
            ),
            (
                "forbidden_t_to_s_edge",
                {0: {1, 2}, 1: {3}, 2: {3}, 3: {0}},
            ),
            (
                "tip_inside_candidate",
                {0: {1, 2}, 1: {3}, 2: set(), 3: set()},
            ),
            (
                "external_entry_into_interior",
                {0: {1, 2}, 1: {3}, 2: {3}, 9: {1}, 3: set()},
            ),
            (
                "internal_cycle",
                {0: {1, 2}, 1: {2, 3}, 2: {1, 3}, 3: set()},
            ),
            (
                "self_loop_entrance",
                {0: {0, 1, 2}, 1: {3}, 2: {3}, 3: set()},
            ),
            (
                "diamond_with_shortcut",
                {0: {1, 2, 3}, 1: {2}, 2: {3}, 3: set()},
            ),
        ]

        for name, graph in cases:
            for include_trivial in (False, True):
                with self.subTest(case=name, include_trivial=include_trivial):
                    expected = brute_superbubbles(graph, include_trivial=include_trivial)
                    actual = _fast_set(graph, include_trivial=include_trivial)
                    self.assertEqual(actual, expected)

    def test_random_directed_graphs(self) -> None:
        rng = random.Random(20261128)
        for trial in range(250):
            n = rng.randint(4, 15)
            prob = rng.choice([0.15, 0.25, 0.35])
            graph: dict[int, set[int]] = {i: set() for i in range(n)}
            for u in range(n):
                for v in range(n):
                    if rng.random() < prob:
                        graph[u].add(v)

            for include_trivial in (False, True):
                expected = brute_superbubbles(graph, include_trivial=include_trivial)
                actual = _fast_set(graph, include_trivial=include_trivial)
                self.assertEqual(
                    actual,
                    expected,
                    msg=f"Mismatch on random graph trial={trial}, include_trivial={include_trivial}, graph={graph}",
                )

    def test_random_dags_with_planted_superbubbles(self) -> None:
        rng = random.Random(424242)
        for trial in range(150):
            n = rng.randint(6, 18)
            graph: dict[int, set[int]] = {i: set() for i in range(n)}
            # Random DAG edges i -> j (i < j)
            for u in range(n):
                for v in range(u + 1, n):
                    if rng.random() < 0.3:
                        graph[u].add(v)
            # Optionally add a few back edges to introduce cycles
            if trial % 3 == 0:
                for _ in range(rng.randint(1, 3)):
                    u = rng.randint(1, n - 1)
                    v = rng.randint(0, u - 1)
                    graph[u].add(v)

            for include_trivial in (False, True):
                expected = brute_superbubbles(graph, include_trivial=include_trivial)
                actual = _fast_set(graph, include_trivial=include_trivial)
                self.assertEqual(
                    actual,
                    expected,
                    msg=f"Mismatch on planted DAG trial={trial}, include_trivial={include_trivial}",
                )


if __name__ == "__main__":
    unittest.main()
