"""De Bruijn graph construction, unitig compaction, and k-mer decomposition."""

from __future__ import annotations

from collections import defaultdict
from dataclasses import dataclass, field

from assembler.kmers import revcomp


class DeBruijnGraph:
    """Directed de Bruijn graph with (k-1)-mer vertices and k-mer edges."""

    def __init__(self, k: int) -> None:
        if k < 2:
            raise ValueError(f"k must be >= 2, got {k}")
        self.k = k
        self.out_edges: dict[str, dict[str, int]] = defaultdict(dict)
        self.in_edges: dict[str, dict[str, int]] = defaultdict(dict)
        self.nodes: set[str] = set()

    def add_kmer(self, kmer: str, count: int = 1) -> None:
        if len(kmer) != self.k:
            raise ValueError(f"Expected k-mer of length {self.k}, got {len(kmer)}")
        u = kmer[:-1]
        v = kmer[1:]
        self.nodes.add(u)
        self.nodes.add(v)
        prev = self.out_edges[u].get(v, 0)
        new_cnt = max(prev, count) if prev else count
        self.out_edges[u][v] = new_cnt
        self.in_edges[v][u] = new_cnt

    def indeg(self, node: str) -> int:
        return len(self.in_edges.get(node, ()))

    def outdeg(self, node: str) -> int:
        return len(self.out_edges.get(node, ()))

    def is_linear(self, node: str) -> bool:
        return self.indeg(node) == 1 and self.outdeg(node) == 1


def build_graph(
    kmer_counts: dict[str, int],
    k: int,
    double_stranded: bool = False,
) -> DeBruijnGraph:
    """BUILD-GRAPH: Construct a directed de Bruijn graph from k-mer counts."""
    dbg = DeBruijnGraph(k)
    for km, cnt in kmer_counts.items():
        if cnt <= 0:
            continue
        dbg.add_kmer(km, cnt)
        if double_stranded:
            rc = revcomp(km)
            if rc != km:
                dbg.add_kmer(rc, cnt)
    return dbg


@dataclass
class Unitig:
    """A compacted non-branching path (unitig) in the de Bruijn graph."""

    uid: int
    seq: str
    k: int
    kmer_counts: list[int] = field(default_factory=list)

    @property
    def length(self) -> int:
        return len(self.seq)

    @property
    def num_kmers(self) -> int:
        return len(self.seq) - self.k + 1

    @property
    def cov(self) -> float:
        if not self.kmer_counts:
            return 0.0
        return sum(self.kmer_counts) / len(self.kmer_counts)

    @property
    def total_weight(self) -> int:
        return sum(self.kmer_counts)

    @property
    def start_k1(self) -> str:
        return self.seq[: self.k - 1]

    @property
    def end_k1(self) -> str:
        return self.seq[-(self.k - 1) :]


class UnitigGraph:
    """Directed graph whose vertices are compacted unitigs and edges are (k-1)-mer overlaps."""

    def __init__(self, k: int) -> None:
        self.k = k
        self.unitigs: dict[int, Unitig] = {}
        self.out_edges: dict[int, set[int]] = defaultdict(set)
        self.in_edges: dict[int, set[int]] = defaultdict(set)
        self._next_uid: int = 0

    def nodes(self) -> list[int]:
        return list(self.unitigs.keys())

    def add_unitig(self, seq: str, kmer_counts: list[int] | None = None) -> int:
        if len(seq) < self.k:
            raise ValueError(f"Unitig length {len(seq)} must be >= k={self.k}")
        expected_kmers = len(seq) - self.k + 1
        if kmer_counts is None:
            counts = [1] * expected_kmers
        else:
            if len(kmer_counts) != expected_kmers:
                raise ValueError(
                    f"kmer_counts length {len(kmer_counts)} != expected {expected_kmers}"
                )
            counts = list(kmer_counts)
        uid = self._next_uid
        self._next_uid += 1
        self.unitigs[uid] = Unitig(uid=uid, seq=seq, k=self.k, kmer_counts=counts)
        self.out_edges[uid] = set()
        self.in_edges[uid] = set()
        return uid

    def add_edge(self, u: int, v: int) -> None:
        if u not in self.unitigs or v not in self.unitigs:
            raise KeyError(f"Both endpoints must exist: {u}, {v}")
        self.out_edges[u].add(v)
        self.in_edges[v].add(u)

    def remove_edge(self, u: int, v: int) -> None:
        self.out_edges.get(u, set()).discard(v)
        self.in_edges.get(v, set()).discard(u)

    def remove_unitig(self, uid: int) -> None:
        if uid not in self.unitigs:
            return
        for p in list(self.in_edges.get(uid, ())):
            self.out_edges[p].discard(uid)
        for s in list(self.out_edges.get(uid, ())):
            self.in_edges[s].discard(uid)
        self.in_edges.pop(uid, None)
        self.out_edges.pop(uid, None)
        self.unitigs.pop(uid, None)

    def indeg(self, uid: int) -> int:
        return len(self.in_edges.get(uid, ()))

    def outdeg(self, uid: int) -> int:
        return len(self.out_edges.get(uid, ()))

    def succs(self, uid: int) -> set[int]:
        return self.out_edges.get(uid, set())

    def preds(self, uid: int) -> set[int]:
        return self.in_edges.get(uid, set())

    def path_sequence(self, path: list[int]) -> str:
        if not path:
            return ""
        parts = [self.unitigs[path[0]].seq]
        overlap = self.k - 1
        for uid in path[1:]:
            parts.append(self.unitigs[uid].seq[overlap:])
        return "".join(parts)

    def path_kmer_counts(self, path: list[int]) -> list[int]:
        counts: list[int] = []
        for uid in path:
            counts.extend(self.unitigs[uid].kmer_counts)
        return counts

    def to_kmers(self) -> dict[str, int]:
        """Decompose all unitigs back into k-mers with coverage counts."""
        return unitigs_to_kmers(self)


def compact_unitigs(dbg: DeBruijnGraph) -> UnitigGraph:
    """COMPACT-UNITIGS: Compact maximal non-branching paths into a UnitigGraph."""
    ug = UnitigGraph(dbg.k)
    visited_edges: set[str] = set()

    # Phase 1: Walk from every branching / dead-end / source vertex
    for u in sorted(dbg.nodes):
        if dbg.is_linear(u):
            continue
        for v in sorted(dbg.out_edges.get(u, ())):
            km = u + v[-1]
            if km in visited_edges:
                continue
            visited_edges.add(km)
            seq_chars = [u, v[-1]]
            counts = [dbg.out_edges[u][v]]
            curr = v
            while dbg.is_linear(curr):
                nxt = next(iter(dbg.out_edges[curr]))
                nxt_km = curr + nxt[-1]
                if nxt_km in visited_edges:
                    break
                visited_edges.add(nxt_km)
                seq_chars.append(nxt[-1])
                counts.append(dbg.out_edges[curr][nxt])
                curr = nxt
            ug.add_unitig("".join(seq_chars), counts)

    # Phase 2: Walk isolated pure cycles (every vertex has indeg == 1 and outdeg == 1)
    for u in sorted(dbg.nodes):
        for v in sorted(dbg.out_edges.get(u, ())):
            km = u + v[-1]
            if km in visited_edges:
                continue
            visited_edges.add(km)
            seq_chars = [u, v[-1]]
            counts = [dbg.out_edges[u][v]]
            curr = v
            while curr != u and dbg.is_linear(curr):
                nxt = next(iter(dbg.out_edges[curr]))
                nxt_km = curr + nxt[-1]
                if nxt_km in visited_edges:
                    break
                visited_edges.add(nxt_km)
                seq_chars.append(nxt[-1])
                counts.append(dbg.out_edges[curr][nxt])
                curr = nxt
            ug.add_unitig("".join(seq_chars), counts)

    # Connect unitigs sharing junction (k-1)-mers
    starts: dict[str, list[int]] = defaultdict(list)
    ends: dict[str, list[int]] = defaultdict(list)
    for uid, ut in ug.unitigs.items():
        starts[ut.start_k1].append(uid)
        ends[ut.end_k1].append(uid)

    for k1, end_uids in ends.items():
        start_uids = starts.get(k1)
        if not start_uids:
            continue
        for u in end_uids:
            for v in start_uids:
                ug.add_edge(u, v)

    return ug


def unitigs_to_kmers(ug: UnitigGraph) -> dict[str, int]:
    """Decompose unitigs back into k-mer counts (tách lại thành k-mer)."""
    k = ug.k
    kmers: dict[str, int] = {}
    for ut in ug.unitigs.values():
        seq = ut.seq
        counts = ut.kmer_counts
        for i in range(len(seq) - k + 1):
            km = seq[i : i + k]
            cnt = counts[i] if i < len(counts) else 1
            prev = kmers.get(km, 0)
            if cnt > prev:
                kmers[km] = cnt
    return kmers


def compact_linear_unitigs(ug: UnitigGraph) -> UnitigGraph:
    """Merge maximal 1-out -> 1-in linear unitig chains in place without re-hashing k-mers."""
    overlap = ug.k - 1
    while True:
        merged_any = False
        for u in sorted(ug.unitigs.keys()):
            if u not in ug.unitigs or ug.outdeg(u) != 1:
                continue
            v = next(iter(ug.succs(u)))
            if v == u or v not in ug.unitigs or ug.indeg(v) != 1:
                continue
            ut_u = ug.unitigs[u]
            ut_v = ug.unitigs[v]
            ut_u.seq = ut_u.seq + ut_v.seq[overlap:]
            ut_u.kmer_counts = ut_u.kmer_counts + ut_v.kmer_counts
            for w in list(ug.succs(v)):
                ug.add_edge(u, w)
            ug.remove_unitig(v)
            merged_any = True
        if not merged_any:
            break
    return ug


def recompact(ug: UnitigGraph) -> UnitigGraph:
    """Decompose unitigs back into k-mers, rebuild DBG, and re-compact unitigs."""
    kmers = unitigs_to_kmers(ug)
    if not kmers:
        return UnitigGraph(ug.k)
    dbg = build_graph(kmers, ug.k, double_stranded=False)
    return compact_unitigs(dbg)
