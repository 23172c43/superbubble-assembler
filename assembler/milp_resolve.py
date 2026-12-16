"""Superbubble-Guided Global MILP simplification (Mode D)."""

from __future__ import annotations

import math
from collections import defaultdict, deque
from dataclasses import dataclass

from assembler.graph import UnitigGraph
from assembler.superbubble import Superbubble, find_superbubbles


@dataclass(frozen=True)
class SuperbubbleChain:
    """A connected chain of sequential/nested superbubbles G_C = (V_C, E_C)."""

    entrance: int
    exit: int
    nodes: frozenset[int]
    edges: tuple[tuple[int, int], ...]


@dataclass
class MILPSolution:
    """Optimal integer copy-number and edge-flow assignment on a SuperbubbleChain."""

    node_copies: dict[int, int]
    edge_flows: dict[tuple[int, int], int]
    objective: float
    backend: str


def _weighted_median(values_weights: list[tuple[float, int]]) -> float:
    """Compute length-weighted median of `(value, weight)` pairs."""
    if not values_weights:
        return 1.0
    ordered = sorted(values_weights, key=lambda vw: vw[0])
    total_w = sum(max(1, w) for _, w in ordered)
    half = total_w / 2.0
    acc = 0.0
    for val, w in ordered:
        acc += max(1, w)
        if acc >= half:
            return float(val)
    return float(ordered[-1][0])


def estimate_baseline_coverage(
    ug: UnitigGraph,
    min_len_factor: int = 5,
) -> float:
    """Estimate haploid 1-copy baseline coverage C_0 from long unitigs.

    Filters long unitigs (L_u >= min_len_factor * k, or top 25% longest), trims
    low/high coverage outliers, computes the length-weighted median, and checks
    whether heterozygous bubble branches indicate that the long-contig median
    represents 2*C_0 (diploid/1:1 mixture).
    """
    if not ug.unitigs:
        return 1.0

    all_uts = [ut for ut in ug.unitigs.values() if ut.cov > 0]
    if not all_uts:
        return 1.0

    # Exclude obvious sequencing-error unitigs (cov <= 2.0) when higher-coverage unitigs exist
    non_err = [ut for ut in all_uts if ut.cov > 2.0]
    pool = non_err if len(non_err) >= 3 else all_uts

    min_len = min_len_factor * ug.k
    long_uts = [ut for ut in pool if ut.length >= min_len]
    if len(long_uts) < 3:
        by_len = sorted(pool, key=lambda u: u.length, reverse=True)
        top_n = max(1, math.ceil(len(by_len) * 0.25))
        long_uts = by_len[:top_n]

    # Trim bottom 10% and top 10% coverage outliers when enough unitigs exist
    by_cov = sorted(long_uts, key=lambda u: u.cov)
    if len(by_cov) >= 10:
        trim = max(1, len(by_cov) // 10)
        trimmed = by_cov[trim : len(by_cov) - trim]
        if trimmed:
            by_cov = trimmed

    med_long = _weighted_median([(ut.cov, ut.length) for ut in by_cov])
    if med_long <= 0:
        return 1.0

    # Check if bubble-interior branches strongly cluster around 0.5 * med_long
    # (diploid heterozygous branches where two branches sum to ~med_long).
    sbs = find_superbubbles(ug, include_trivial=False)
    paired_half_covs: list[tuple[float, int]] = []
    half_hits = 0
    total_checked_sbs = 0

    for sb in sbs:
        interior_uts = [ug.unitigs[u] for u in sb.interior if u in ug.unitigs and ug.unitigs[u].cov > 1.5]
        if len(interior_uts) < 2:
            continue
        total_checked_sbs += 1
        near_half = [u for u in interior_uts if 0.30 * med_long <= u.cov <= 0.72 * med_long]
        if len(near_half) >= 2:
            # Check if top two near-half branches sum close to med_long (diploid)
            near_half.sort(key=lambda u: u.cov, reverse=True)
            pair_sum = near_half[0].cov + near_half[1].cov
            if 0.70 * med_long <= pair_sum <= 1.35 * med_long:
                half_hits += 1
                paired_half_covs.append((near_half[0].cov, near_half[0].length))
                paired_half_covs.append((near_half[1].cov, near_half[1].length))

    if total_checked_sbs >= 2 and (half_hits / total_checked_sbs) >= 0.30 and paired_half_covs:
        return max(1.0, _weighted_median(paired_half_covs))

    return max(1.0, med_long)


def _find_linear_bridge(ug: UnitigGraph, t1: int, s2: int) -> list[int] | None:
    """Return linear bridge nodes strictly between `t1` and `s2`, or None."""
    if t1 == s2:
        return []
    if ug.outdeg(t1) != 1 or ug.indeg(s2) != 1:
        return None
    bridge: list[int] = []
    cur = next(iter(ug.succs(t1)))
    seen = {t1}
    while cur != s2:
        if cur in seen or ug.indeg(cur) != 1 or ug.outdeg(cur) != 1:
            return None
        seen.add(cur)
        bridge.append(cur)
        cur = next(iter(ug.succs(cur)))
    return bridge


def group_into_chains(
    ug: UnitigGraph,
    sbs: list[Superbubble] | None = None,
    max_nodes: int = 128,
) -> list[SuperbubbleChain]:
    """Group non-nested superbubbles into connected SuperbubbleChain subgraphs."""
    if sbs is None:
        sbs = find_superbubbles(ug, include_trivial=False)
    if not sbs:
        return []

    # 1. Remove superbubbles strictly contained inside a larger superbubble
    outer_sbs: list[Superbubble] = []
    for i, sb_i in enumerate(sbs):
        contained = False
        for j, sb_j in enumerate(sbs):
            if i != j and len(sb_i.nodes) < len(sb_j.nodes) and sb_i.nodes.issubset(sb_j.nodes):
                contained = True
                break
        if not contained:
            outer_sbs.append(sb_i)

    # Deduplicate and filter by max_nodes
    outer_sbs = [sb for sb in outer_sbs if len(sb.nodes) <= max_nodes]
    if not outer_sbs:
        return []

    by_entrance: dict[int, Superbubble] = {sb.entrance: sb for sb in outer_sbs}
    by_exit: dict[int, Superbubble] = {sb.exit: sb for sb in outer_sbs}

    # 2. Build sequential links B1 -> B2 when t1 == s2 or connected by a unique linear bridge
    next_link: dict[int, tuple[int, list[int]]] = {}
    has_prev: set[int] = set()

    for sb in outer_sbs:
        t1 = sb.exit
        if t1 in by_entrance and by_entrance[t1].entrance != sb.entrance:
            nxt_sb = by_entrance[t1]
            next_link[sb.entrance] = (nxt_sb.entrance, [])
            has_prev.add(nxt_sb.entrance)
            continue
        if ug.outdeg(t1) == 1:
            # Walk along unique linear path until hitting a superbubble entrance or dead/branch
            cur = next(iter(ug.succs(t1)))
            bridge: list[int] = []
            seen = set(sb.nodes)
            while cur not in by_entrance and cur not in seen and ug.indeg(cur) == 1 and ug.outdeg(cur) == 1:
                seen.add(cur)
                bridge.append(cur)
                cur = next(iter(ug.succs(cur)))
            if cur in by_entrance and cur not in seen and ug.indeg(cur) == 1:
                next_link[sb.entrance] = (cur, bridge)
                has_prev.add(cur)

    # 3. Assemble maximal chains respecting max_nodes and DAG property
    used_entrances: set[int] = set()
    ordered_starts = sorted([sb.entrance for sb in outer_sbs if sb.entrance not in has_prev])
    # Fallback for cyclic chain links (should not happen in superbubbles, but safe)
    for sb in sorted(outer_sbs, key=lambda s: s.entrance):
        if sb.entrance not in ordered_starts:
            ordered_starts.append(sb.entrance)

    chains: list[SuperbubbleChain] = []
    for start_ent in ordered_starts:
        if start_ent in used_entrances:
            continue
        cur_ent = start_ent
        cur_sb = by_entrance[cur_ent]
        used_entrances.add(cur_ent)

        chain_nodes: set[int] = set(cur_sb.nodes)
        chain_exit = cur_sb.exit

        while cur_ent in next_link:
            nxt_ent, bridge = next_link[cur_ent]
            if nxt_ent in used_entrances:
                break
            nxt_sb = by_entrance[nxt_ent]
            proposed = chain_nodes | set(bridge) | set(nxt_sb.nodes)
            if len(proposed) > max_nodes:
                break
            chain_nodes = proposed
            chain_exit = nxt_sb.exit
            used_entrances.add(nxt_ent)
            cur_ent = nxt_ent

        # Extract induced edges within chain_nodes
        edges: list[tuple[int, int]] = []
        for u in sorted(chain_nodes):
            for v in sorted(ug.succs(u)):
                if v in chain_nodes:
                    edges.append((u, v))

        if start_ent != chain_exit and edges:
            chains.append(
                SuperbubbleChain(
                    entrance=start_ent,
                    exit=chain_exit,
                    nodes=frozenset(chain_nodes),
                    edges=tuple(edges),
                )
            )

    return chains


def _solve_with_scipy(
    ug: UnitigGraph,
    chain: SuperbubbleChain,
    c0: float,
    x_max: int,
    lambda_pen: float,
) -> MILPSolution | None:
    """Solve chain MILP via scipy.optimize.milp (HiGHS) if installed."""
    try:
        import numpy as np
        from scipy.optimize import Bounds, LinearConstraint, milp
    except ImportError:
        return None

    nodes = sorted(chain.nodes)
    edges = list(chain.edges)
    n_v = len(nodes)
    n_e = len(edges)
    node_idx = {u: i for i, u in enumerate(nodes)}
    edge_idx = {e: n_v + i for i, e in enumerate(edges)}
    d_offset = n_v + n_e
    n_vars = 2 * n_v + n_e

    # Variable vector: [x_u (n_v), f_uv (n_e), d_u (n_v)]
    c = np.zeros(n_vars, dtype=float)
    for i, u in enumerate(nodes):
        c[d_offset + i] = float(ug.unitigs[u].length)
    for j in range(n_e):
        c[n_v + j] = float(lambda_pen)

    integrality = np.zeros(n_vars, dtype=int)
    integrality[: n_v + n_e] = 1

    lb = np.zeros(n_vars, dtype=float)
    ub = np.full(n_vars, np.inf, dtype=float)
    ub[: n_v + n_e] = float(x_max)
    lb[node_idx[chain.entrance]] = 1.0
    lb[node_idx[chain.exit]] = 1.0

    rows_A: list[np.ndarray] = []
    rows_lb: list[float] = []
    rows_ub: list[float] = []

    in_edges_map: dict[int, list[tuple[int, int]]] = defaultdict(list)
    out_edges_map: dict[int, list[tuple[int, int]]] = defaultdict(list)
    for e in edges:
        out_edges_map[e[0]].append(e)
        in_edges_map[e[1]].append(e)

    # Flow conservation
    for u in nodes:
        if u != chain.entrance:
            row = np.zeros(n_vars, dtype=float)
            row[node_idx[u]] = -1.0
            for e in in_edges_map[u]:
                row[edge_idx[e]] = 1.0
            rows_A.append(row)
            rows_lb.append(0.0)
            rows_ub.append(0.0)
        if u != chain.exit:
            row = np.zeros(n_vars, dtype=float)
            row[node_idx[u]] = -1.0
            for e in out_edges_map[u]:
                row[edge_idx[e]] = 1.0
            rows_A.append(row)
            rows_lb.append(0.0)
            rows_ub.append(0.0)

    # x_S == x_T
    row_st = np.zeros(n_vars, dtype=float)
    row_st[node_idx[chain.entrance]] = 1.0
    row_st[node_idx[chain.exit]] = -1.0
    rows_A.append(row_st)
    rows_lb.append(0.0)
    rows_ub.append(0.0)

    # Linearized |x_u * C0 - c_u| <= d_u
    for i, u in enumerate(nodes):
        cov_u = float(ug.unitigs[u].cov)
        r1 = np.zeros(n_vars, dtype=float)
        r1[d_offset + i] = 1.0
        r1[i] = -float(c0)
        rows_A.append(r1)
        rows_lb.append(-cov_u)
        rows_ub.append(np.inf)

        r2 = np.zeros(n_vars, dtype=float)
        r2[d_offset + i] = 1.0
        r2[i] = float(c0)
        rows_A.append(r2)
        rows_lb.append(cov_u)
        rows_ub.append(np.inf)

    A_mat = np.vstack(rows_A)
    res = milp(
        c=c,
        integrality=integrality,
        bounds=Bounds(lb, ub),
        constraints=LinearConstraint(A_mat, rows_lb, rows_ub),
    )
    if not res.success or res.x is None:
        return None

    node_copies = {u: int(round(res.x[node_idx[u]])) for u in nodes}
    edge_flows = {e: int(round(res.x[edge_idx[e]])) for e in edges}
    return MILPSolution(
        node_copies=node_copies,
        edge_flows=edge_flows,
        objective=float(res.fun),
        backend="scipy_highs",
    )


def _solve_with_pulp(
    ug: UnitigGraph,
    chain: SuperbubbleChain,
    c0: float,
    x_max: int,
    lambda_pen: float,
) -> MILPSolution | None:
    """Solve chain MILP via PuLP (CBC) if installed."""
    try:
        import pulp
    except ImportError:
        return None

    nodes = sorted(chain.nodes)
    edges = list(chain.edges)
    prob = pulp.LpProblem("superbubble_chain", pulp.LpMinimize)

    x = {
        u: pulp.LpVariable(
            f"x_{u}",
            lowBound=1 if u in (chain.entrance, chain.exit) else 0,
            upBound=x_max,
            cat="Integer",
        )
        for u in nodes
    }
    f = {
        (u, v): pulp.LpVariable(f"f_{u}_{v}", lowBound=0, upBound=x_max, cat="Integer")
        for (u, v) in edges
    }
    d = {u: pulp.LpVariable(f"d_{u}", lowBound=0, cat="Continuous") for u in nodes}

    in_edges_map: dict[int, list[tuple[int, int]]] = defaultdict(list)
    out_edges_map: dict[int, list[tuple[int, int]]] = defaultdict(list)
    for e in edges:
        out_edges_map[e[0]].append(e)
        in_edges_map[e[1]].append(e)

    prob += x[chain.entrance] == x[chain.exit]
    for u in nodes:
        if u != chain.entrance:
            prob += pulp.lpSum(f[e] for e in in_edges_map[u]) == x[u]
        if u != chain.exit:
            prob += pulp.lpSum(f[e] for e in out_edges_map[u]) == x[u]
        cov_u = ug.unitigs[u].cov
        prob += d[u] >= x[u] * c0 - cov_u
        prob += d[u] >= cov_u - x[u] * c0

    prob += pulp.lpSum(ug.unitigs[u].length * d[u] for u in nodes) + lambda_pen * pulp.lpSum(
        f[e] for e in edges
    )
    status = prob.solve(pulp.PULP_CBC_CMD(msg=False))
    if pulp.LpStatus[status] != "Optimal":
        return None

    node_copies = {u: int(round(pulp.value(x[u]))) for u in nodes}
    edge_flows = {e: int(round(pulp.value(f[e]))) for e in edges}
    return MILPSolution(
        node_copies=node_copies,
        edge_flows=edge_flows,
        objective=float(pulp.value(prob.objective)),
        backend="pulp_cbc",
    )


def _integer_compositions(total: int, parts: int) -> list[tuple[int, ...]]:
    """Yield all tuples of `parts` non-negative integers summing to `total`."""
    if parts == 1:
        return [(total,)]
    if total == 0:
        return [(0,) * parts]
    out: list[tuple[int, ...]] = []
    for first in range(total + 1):
        for rest in _integer_compositions(total - first, parts - 1):
            out.append((first,) + rest)
    return out


def _solve_exact_bnb(
    ug: UnitigGraph,
    chain: SuperbubbleChain,
    c0: float,
    x_max: int,
    lambda_pen: float,
    max_states: int = 200000,
) -> MILPSolution | None:
    """Exact pure-Python topological Branch-and-Bound solver for chain MILP.

    Exploits the DAG structure of SuperbubbleChain: once outgoing edge flows of
    earlier topological nodes are chosen, every internal node's copy count x_u is
    uniquely determined by incoming flow conservation.
    """
    nodes = sorted(chain.nodes)
    edges = list(chain.edges)
    out_edges_map: dict[int, list[tuple[int, int]]] = defaultdict(list)
    in_deg: dict[int, int] = {u: 0 for u in nodes}
    for u, v in edges:
        out_edges_map[u].append((u, v))
        in_deg[v] += 1

    # Topological order via Kahn's algorithm
    q: deque[int] = deque([u for u in nodes if in_deg[u] == 0])
    topo: list[int] = []
    while q:
        u = q.popleft()
        topo.append(u)
        for _, v in out_edges_map[u]:
            in_deg[v] -= 1
            if in_deg[v] == 0:
                q.append(v)

    if len(topo) != len(nodes) or topo[0] != chain.entrance or topo[-1] != chain.exit:
        return None

    # Precompute node lengths, observed coverages, and minimum possible deviation per node
    lengths = {u: float(ug.unitigs[u].length) for u in nodes}
    covs = {u: float(ug.unitigs[u].cov) for u in nodes}
    min_node_cost: dict[int, float] = {}
    for u in nodes:
        lo_k = 1 if u in (chain.entrance, chain.exit) else 0
        best_dev = min(abs(k * c0 - covs[u]) for k in range(lo_k, x_max + 1))
        min_node_cost[u] = lengths[u] * best_dev

    internal_topo = topo[:-1]  # all nodes except exit T (T has no outgoing edges inside chain)
    n_internal = len(internal_topo)

    # Suffix lower bounds on internal nodes (index i .. n_internal - 1)
    suffix_lb = [0.0] * (n_internal + 1)
    for i in range(n_internal - 1, -1, -1):
        u = internal_topo[i]
        # Every internal node with copy >= 0 also needs outgoing flow == x_u (at least 0)
        suffix_lb[i] = suffix_lb[i + 1] + min_node_cost[u]

    best_obj = float("inf")
    best_x: dict[int, int] | None = None
    best_f: dict[tuple[int, int], int] | None = None
    states_visited = 0

    # Pre-order candidate x_S values closest to average of c_S and c_T
    target_xs = (covs[chain.entrance] + covs[chain.exit]) / (2.0 * c0)
    xs_candidates = sorted(
        range(1, x_max + 1),
        key=lambda val: (abs(val - target_xs), val),
    )

    in_flow: dict[int, int] = {u: 0 for u in nodes}
    cur_x: dict[int, int] = {}
    cur_f: dict[tuple[int, int], int] = {}

    def dfs(idx: int, acc_cost: float, exit_cost: float) -> None:
        nonlocal best_obj, best_x, best_f, states_visited
        if states_visited >= max_states:
            return
        states_visited += 1

        if acc_cost + suffix_lb[idx] + exit_cost >= best_obj - 1e-9:
            return

        if idx == n_internal:
            # At exit T: inflow[T] == x_S automatically holds by DAG flow conservation
            total_obj = acc_cost + exit_cost
            if total_obj < best_obj - 1e-9:
                best_obj = total_obj
                best_x = dict(cur_x)
                best_x[chain.exit] = cur_x[chain.entrance]
                best_f = dict(cur_f)
            return

        u = internal_topo[idx]
        xu = cur_x[chain.entrance] if u == chain.entrance else in_flow[u]
        if xu > x_max:
            return
        cur_x[u] = xu
        node_cost = lengths[u] * abs(xu * c0 - covs[u])
        new_acc = acc_cost + node_cost + lambda_pen * xu
        if new_acc + suffix_lb[idx + 1] + exit_cost >= best_obj - 1e-9:
            return

        outs = out_edges_map[u]
        if not outs:
            return
        if len(outs) == 1:
            e = outs[0]
            v = e[1]
            cur_f[e] = xu
            in_flow[v] += xu
            dfs(idx + 1, new_acc, exit_cost)
            in_flow[v] -= xu
            return

        # Order outgoing edge flow compositions closest to observed downstream coverages
        comps = _integer_compositions(xu, len(outs))
        if len(comps) > 1:
            target_shares = [covs[e[1]] / c0 for e in outs]
            comps.sort(
                key=lambda comp: sum(
                    lengths[outs[j][1]] * abs(comp[j] - target_shares[j])
                    for j in range(len(outs))
                )
            )

        for comp in comps:
            for e, fl in zip(outs, comp):
                cur_f[e] = fl
                in_flow[e[1]] += fl
            dfs(idx + 1, new_acc, exit_cost)
            for e, fl in zip(outs, comp):
                in_flow[e[1]] -= fl

    for xs in xs_candidates:
        cur_x[chain.entrance] = xs
        exit_cost = lengths[chain.exit] * abs(xs * c0 - covs[chain.exit])
        if exit_cost + suffix_lb[0] >= best_obj - 1e-9:
            continue
        dfs(0, 0.0, exit_cost)

    if best_x is None or best_f is None:
        return None
    return MILPSolution(
        node_copies=best_x,
        edge_flows=best_f,
        objective=best_obj,
        backend="exact_bnb",
    )


def solve_chain_milp(
    ug: UnitigGraph,
    chain: SuperbubbleChain,
    c0: float,
    lambda_pen: float = 0.1,
    backend: str = "auto",
) -> MILPSolution | None:
    """Solve the copy-number & edge-flow MILP on a single SuperbubbleChain."""
    if c0 <= 0:
        c0 = 1.0
    max_cov = max(ug.unitigs[u].cov for u in chain.nodes)
    x_max = max(2, math.ceil(max_cov / c0) + 2)

    if backend in ("auto", "scipy"):
        sol = _solve_with_scipy(ug, chain, c0, x_max, lambda_pen)
        if sol is not None:
            return sol
        if backend == "scipy":
            return None

    if backend in ("auto", "pulp"):
        sol = _solve_with_pulp(ug, chain, c0, x_max, lambda_pen)
        if sol is not None:
            return sol
        if backend == "pulp":
            return None

    if backend in ("auto", "exact_bnb"):
        return _solve_exact_bnb(ug, chain, c0, x_max, lambda_pen)

    raise ValueError(f"Unsupported MILP backend: {backend!r}")


def _untangle_separated_junctions(
    ug: UnitigGraph,
    chain: SuperbubbleChain,
    sol: MILPSolution,
    c0: float,
) -> bool:
    """Split multi-copy interior bottleneck nodes when incoming/outgoing coverages clearly separate.

    If incoming and outgoing branches have similar coverages (e.g. diploid 1:1),
    keep the junction intact to guarantee zero switch errors.
    """
    changed = False
    for u in sorted(chain.nodes):
        if u in (chain.entrance, chain.exit) or u not in ug.unitigs:
            continue
        if sol.node_copies.get(u, 0) < 2:
            continue
        preds = [p for p in ug.preds(u) if p in ug.unitigs and sol.edge_flows.get((p, u), 0) > 0]
        succs = [v for v in ug.succs(u) if v in ug.unitigs and sol.edge_flows.get((u, v), 0) > 0]
        if len(preds) != 2 or len(succs) != 2:
            continue

        p_covs = sorted(ug.unitigs[p].cov for p in preds)
        s_covs = sorted(ug.unitigs[v].cov for v in succs)
        # Require strong coverage separation (>= 0.35 * C0 and ratio >= 1.4) on both sides
        if (p_covs[1] - p_covs[0]) < 0.35 * c0 or (s_covs[1] - s_covs[0]) < 0.35 * c0:
            continue
        if p_covs[1] < 1.4 * max(1.0, p_covs[0]) or s_covs[1] < 1.4 * max(1.0, s_covs[0]):
            continue

        # Pair low-with-low and high-with-high if flows match on both sides
        preds_sorted = sorted(preds, key=lambda p: ug.unitigs[p].cov)
        succs_sorted = sorted(succs, key=lambda v: ug.unitigs[v].cov)
        f_p0 = sol.edge_flows.get((preds_sorted[0], u), 0)
        f_p1 = sol.edge_flows.get((preds_sorted[1], u), 0)
        f_s0 = sol.edge_flows.get((u, succs_sorted[0]), 0)
        f_s1 = sol.edge_flows.get((u, succs_sorted[1]), 0)
        if f_p0 != f_s0 or f_p1 != f_s1:
            continue

        ut = ug.unitigs[u]
        tot_f = max(1, f_p0 + f_p1)
        low_counts = [max(1, int(round(c * (f_p0 / tot_f)))) for c in ut.kmer_counts]
        high_counts = [max(1, c - lc) for c, lc in zip(ut.kmer_counts, low_counts)]
        clone_low = ug.add_unitig(ut.seq, low_counts)
        clone_high = ug.add_unitig(ut.seq, high_counts)

        ug.add_edge(preds_sorted[0], clone_low)
        ug.add_edge(clone_low, succs_sorted[0])
        ug.add_edge(preds_sorted[1], clone_high)
        ug.add_edge(clone_high, succs_sorted[1])
        ug.remove_unitig(u)
        changed = True

    return changed


def _prune_obvious_error_branches(ug: UnitigGraph, c0: float) -> int:
    """Stage-1 light error cleaning: prune strictly ultra-low-cov sequencing error bubbles.

    Only removes 1-in-1-out unitigs `u` with `u.cov <= min(2.5, 0.2 * c0)` when `c0 >= 6.0`
    and `u` sits in parallel with a well-supported sibling (`sib.cov >= 0.45 * c0`),
    preserving all biological variants/strains for global MILP.
    """
    if c0 < 6.0:
        return 0
    err_thresh = min(2.5, 0.20 * c0)
    removed = 0
    for uid in sorted(list(ug.unitigs.keys())):
        if uid not in ug.unitigs:
            continue
        ut = ug.unitigs[uid]
        if ut.cov > err_thresh or ug.indeg(uid) != 1 or ug.outdeg(uid) != 1:
            continue
        s = next(iter(ug.preds(uid)))
        t = next(iter(ug.succs(uid)))
        if s == uid or t == uid or s == t:
            continue
        # Check if another path/branch from s to t (or s out-neighbor) has strong coverage
        has_strong_alt = any(
            sib != uid and sib in ug.unitigs and ug.unitigs[sib].cov >= 0.45 * c0
            for sib in ug.succs(s)
        )
        if has_strong_alt:
            ug.remove_unitig(uid)
            removed += 1
    return removed


def resolve_superbubble_chains_milp(
    ug: UnitigGraph,
    lambda_pen: float = 0.1,
    max_chain_nodes: int = 128,
    baseline_cov: float | None = None,
    backend: str = "auto",
) -> int:
    """Mode D: Detect superbubble chains and solve global copy-number/flow MILP."""
    if not ug.unitigs:
        return 0

    c0 = baseline_cov if baseline_cov is not None else estimate_baseline_coverage(ug)
    err_pruned = _prune_obvious_error_branches(ug, c0) if baseline_cov is None else 0
    if err_pruned > 0:
        from assembler.graph import compact_linear_unitigs

        compact_linear_unitigs(ug)
        if baseline_cov is None:
            c0 = estimate_baseline_coverage(ug)

    sbs = find_superbubbles(ug, include_trivial=False)
    chains = group_into_chains(ug, sbs, max_nodes=max_chain_nodes)

    total_resolved = err_pruned
    for chain in chains:
        if not chain.nodes.issubset(ug.unitigs.keys()):
            continue

        sol = solve_chain_milp(ug, chain, c0=c0, lambda_pen=lambda_pen, backend=backend)
        if sol is None:
            continue

        changed = False
        for u in sorted(chain.nodes):
            if u in (chain.entrance, chain.exit):
                continue
            if sol.node_copies.get(u, 0) == 0 and u in ug.unitigs:
                ug.remove_unitig(u)
                changed = True

        for u, v in chain.edges:
            if u in ug.unitigs and v in ug.unitigs and sol.edge_flows.get((u, v), 0) == 0:
                if v in ug.succs(u):
                    ug.remove_edge(u, v)
                    changed = True

        if _untangle_separated_junctions(ug, chain, sol, c0):
            changed = True

        if changed:
            total_resolved += 1

    return total_resolved
