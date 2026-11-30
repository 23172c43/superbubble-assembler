"""Simple bubble popping and Tour-Bus-lite parallel path collapsing."""

from __future__ import annotations

import heapq
from collections import defaultdict

from assembler.graph import UnitigGraph


def _levenshtein(a: str, b: str) -> int:
    """Compute exact Levenshtein edit distance after stripping common prefix/suffix."""
    if a == b:
        return 0
    la, lb = len(a), len(b)
    # Strip common prefix
    p = 0
    limit = min(la, lb)
    while p < limit and a[p] == b[p]:
        p += 1
    # Strip common suffix
    s = 0
    while s < (limit - p) and a[la - 1 - s] == b[lb - 1 - s]:
        s += 1
    a = a[p : la - s]
    b = b[p : lb - s]
    la, lb = len(a), len(b)
    if la == 0:
        return lb
    if lb == 0:
        return la
    if la < lb:
        a, b = b, a
        la, lb = lb, la
    prev = list(range(lb + 1))
    for i, ca in enumerate(a, 1):
        curr = [i] + [0] * lb
        for j, cb in enumerate(b, 1):
            cost = 0 if ca == cb else 1
            curr[j] = min(
                prev[j] + 1,      # deletion
                curr[j - 1] + 1,  # insertion
                prev[j - 1] + cost,  # substitution
            )
        prev = curr
    return prev[lb]


def sequence_identity(a: str, b: str, min_identity: float = 0.0) -> float:
    """Return normalized edit-distance identity in [0.0, 1.0]."""
    max_len = max(len(a), len(b))
    if max_len == 0:
        return 1.0
    if min_identity > 0.0 and abs(len(a) - len(b)) / max_len > (1.0 - min_identity) + 1e-9:
        return 0.0
    dist = _levenshtein(a, b)
    return 1.0 - (dist / max_len)


def _transfer_coverage(ug: UnitigGraph, winner_uids: list[int], loser_uids: list[int]) -> None:
    """Add average coverage from removed branch unitigs into winning unitigs."""
    if not winner_uids or not loser_uids:
        return
    total_loser_cov = sum(ug.unitigs[uid].cov for uid in loser_uids if uid in ug.unitigs)
    bonus = int(round(total_loser_cov))
    if bonus <= 0:
        return
    for uid in winner_uids:
        if uid in ug.unitigs:
            ut = ug.unitigs[uid]
            ut.kmer_counts = [c + bonus for c in ut.kmer_counts]


def simple_bubbles(
    ug: UnitigGraph,
    max_len: int | None = None,
    min_identity: float = 0.7,
) -> int:
    """SIMPLE-BUBBLES: Pop parallel 1-in-1-out unitig branches between the same (s, t)."""
    if max_len is None:
        max_len = 4 * ug.k

    popped = 0
    while True:
        # Group linear branch unitigs by (pred, succ)
        groups: dict[tuple[int, int], list[int]] = defaultdict(list)
        for uid, ut in ug.unitigs.items():
            if ug.indeg(uid) != 1 or ug.outdeg(uid) != 1:
                continue
            if ut.length > max_len:
                continue
            s = next(iter(ug.preds(uid)))
            t = next(iter(ug.succs(uid)))
            if s == uid or t == uid or s == t:
                continue
            groups[(s, t)].append(uid)

        changed_this_round = False
        for (s, t), branches in sorted(groups.items()):
            branches = [b for b in branches if b in ug.unitigs]
            if len(branches) < 2:
                continue
            # Rank branches: highest coverage, then longest, then smallest uid
            branches.sort(
                key=lambda b: (ug.unitigs[b].cov, ug.unitigs[b].length, -b),
                reverse=True,
            )
            winner = branches[0]
            winner_seq = ug.unitigs[winner].seq
            to_drop = [
                b
                for b in branches[1:]
                if sequence_identity(winner_seq, ug.unitigs[b].seq, min_identity=min_identity) >= min_identity
            ]
            if not to_drop:
                continue
            _transfer_coverage(ug, [winner], to_drop)
            for b in to_drop:
                ug.remove_unitig(b)
            popped += 1
            changed_this_round = True

        if not changed_this_round:
            break

    return popped


def _reconstruct_path(parent: dict[int, int | None], node: int) -> list[int]:
    path: list[int] = []
    cur: int | None = node
    while cur is not None:
        path.append(cur)
        cur = parent.get(cur)
    path.reverse()
    return path


def _path_support(ug: UnitigGraph, path: list[int]) -> tuple[float, int]:
    """Return (min_cov, total_weight) for internal nodes of a path."""
    if not path:
        return (0.0, 0)
    covs = [ug.unitigs[u].cov for u in path]
    weights = sum(ug.unitigs[u].total_weight for u in path)
    return (min(covs), weights)


def tour_bus_lite(
    ug: UnitigGraph,
    max_len: int | None = None,
    min_identity: float = 0.78,
    max_visited: int = 64,
) -> int:
    """TOUR-BUS-LITE: Bounded Dijkstra parallel-path bubble collapsing."""
    if max_len is None:
        max_len = 6 * ug.k

    collapsed = 0
    overlap = ug.k - 1

    while True:
        collapsed_in_pass = 0
        candidates = sorted(uid for uid in ug.unitigs if ug.outdeg(uid) >= 2)

        for s in candidates:
            if s not in ug.unitigs or ug.outdeg(s) < 2:
                continue
            dist: dict[int, int] = {s: 0}
            parent: dict[int, int | None] = {s: None}
            pq: list[tuple[int, int]] = [(0, s)]
            visited_count = 0
            collapsed_at_s = False

            while pq and visited_count < max_visited and not collapsed_at_s:
                d, u = heapq.heappop(pq)
                if u not in ug.unitigs or d > dist.get(u, max_len + 1):
                    continue
                visited_count += 1

                for v in sorted(ug.succs(u)):
                    if v == s or v not in ug.unitigs:
                        continue
                    step_len = ug.unitigs[v].length - overlap
                    nd = d + max(1, step_len)
                    if nd > max_len:
                        continue

                    if v not in dist:
                        dist[v] = nd
                        parent[v] = u
                        heapq.heappush(pq, (nd, v))
                    else:
                        # Potential convergence at v: compare existing path vs u -> v
                        p1 = _reconstruct_path(parent, v)
                        p2 = _reconstruct_path(parent, u) + [v]
                        if p1 == p2:
                            continue
                        if not all(x in ug.unitigs for x in p1) or not all(x in ug.unitigs for x in p2):
                            continue

                        # Trim common prefix up to divergence point (LCA)
                        lca_idx = 0
                        min_p = min(len(p1), len(p2))
                        while lca_idx + 1 < min_p and p1[lca_idx + 1] == p2[lca_idx + 1]:
                            lca_idx += 1
                        sub1 = p1[lca_idx:]
                        sub2 = p2[lca_idx:]
                        if len(sub1) < 2 or len(sub2) < 2:
                            continue

                        # Ensure internal paths are disjoint so removal is clean
                        in1 = set(sub1[1:-1])
                        in2 = set(sub2[1:-1])
                        if in1 & in2:
                            continue

                        seq1 = ug.path_sequence(sub1)
                        seq2 = ug.path_sequence(sub2)
                        if sequence_identity(seq1, seq2, min_identity=min_identity) < min_identity:
                            continue

                        # Decide winner vs loser by internal support
                        sup1 = _path_support(ug, sub1[1:-1] if len(sub1) > 2 else sub1)
                        sup2 = _path_support(ug, sub2[1:-1] if len(sub2) > 2 else sub2)
                        if sup1 >= sup2:
                            win_sub, lose_sub = sub1, sub2
                        else:
                            win_sub, lose_sub = sub2, sub1

                        lose_inner = lose_sub[1:-1]
                        win_inner = win_sub[1:-1]

                        if lose_inner:
                            allowed = set(lose_sub)
                            safe = all(
                                ug.preds(x).issubset(allowed) and ug.succs(x).issubset(allowed)
                                for x in lose_inner
                            )
                            if not safe:
                                continue
                            _transfer_coverage(ug, win_inner or [win_sub[0]], lose_inner)
                            for x in lose_inner:
                                ug.remove_unitig(x)
                        else:
                            ug.remove_edge(lose_sub[0], lose_sub[1])

                        collapsed += 1
                        collapsed_in_pass += 1
                        collapsed_at_s = True
                        break

        if collapsed_in_pass == 0:
            break

    return collapsed
