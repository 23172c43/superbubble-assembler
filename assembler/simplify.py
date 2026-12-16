"""Graph simplification orchestrator (modes A/B/C) and FASTA export."""

from __future__ import annotations

from dataclasses import asdict, dataclass
from pathlib import Path

from assembler.bubbles import simple_bubbles, tour_bus_lite
from assembler.graph import UnitigGraph, compact_linear_unitigs, recompact
from assembler.kmers import revcomp
from assembler.milp_resolve import resolve_superbubble_chains_milp
from assembler.superbubble import resolve_superbubbles
from assembler.tips import remove_tips


@dataclass
class SimplifyStats:
    """Counts of simplification operations applied across rounds."""

    mode: str
    rounds: int = 0
    tips_removed: int = 0
    simple_bubbles_popped: int = 0
    tour_bus_collapsed: int = 0
    superbubbles_resolved: int = 0
    milp_chains_resolved: int = 0

    def to_dict(self) -> dict[str, int | str]:
        return asdict(self)


def simplify_graph(
    ug: UnitigGraph,
    mode: str = "C",
    max_rounds: int = 5,
    max_tip_len: int | None = None,
    max_bubble_len: int | None = None,
    min_identity: float = 0.75,
    max_superbubble_nodes: int = 128,
    milp_lambda: float = 0.1,
    milp_baseline_cov: float | None = None,
) -> tuple[UnitigGraph, SimplifyStats]:
    """SIMPLIFY: Simplify a UnitigGraph according to mode A, B, C, or D.

    Modes:
      - A: Tip removal only (`REMOVE-TIPS`).
      - B: Tip removal + simple bubbles + Tour-Bus-lite (`REMOVE-TIPS`, `SIMPLE-BUBBLES`, `TOUR-BUS-LITE`).
      - C: Full greedy pipeline including superbubble resolution (`FIND-EXIT`, `RESOLVE`, `SUPER-BUBBLES`).
      - D: Superbubble-Guided Global MILP (`REMOVE-TIPS`, `resolve_superbubble_chains_milp`).
    """
    mode_norm = mode.upper()
    if mode_norm not in {"A", "B", "C", "D"}:
        raise ValueError(f"Unsupported simplification mode {mode!r}; expected A, B, C, or D")

    stats = SimplifyStats(mode=mode_norm)

    for rnd in range(1, max_rounds + 1):
        stats.rounds = rnd
        changed = 0

        t_cnt = remove_tips(ug, max_tip_len=max_tip_len)
        stats.tips_removed += t_cnt
        changed += t_cnt

        if mode_norm in {"B", "C"}:
            sb_cnt = simple_bubbles(ug, max_len=max_bubble_len, min_identity=min_identity)
            stats.simple_bubbles_popped += sb_cnt
            changed += sb_cnt

            tb_cnt = tour_bus_lite(ug, max_len=max_bubble_len, min_identity=min_identity)
            stats.tour_bus_collapsed += tb_cnt
            changed += tb_cnt

        if mode_norm == "C":
            sup_cnt = resolve_superbubbles(ug, max_nodes=max_superbubble_nodes)
            stats.superbubbles_resolved += sup_cnt
            changed += sup_cnt

        if mode_norm == "D":
            milp_cnt = resolve_superbubble_chains_milp(
                ug,
                lambda_pen=milp_lambda,
                max_chain_nodes=max_superbubble_nodes,
                baseline_cov=milp_baseline_cov,
            )
            stats.milp_chains_resolved += milp_cnt
            changed += milp_cnt
            ug = compact_linear_unitigs(ug)
        else:
            ug = recompact(ug)

        if changed == 0:
            break

    return ug, stats


def export_fasta(
    ug: UnitigGraph,
    output_path: str | Path,
    min_len: int = 0,
    dedup_rc: bool = True,
    prefix: str = "ctg",
    line_width: int = 80,
) -> list[tuple[str, str, float]]:
    """Export assembled unitigs/contigs to a FASTA file."""
    out = Path(output_path)
    out.parent.mkdir(parents=True, exist_ok=True)

    candidates = sorted(
        ug.unitigs.values(),
        key=lambda u: (-u.length, -u.cov, u.seq),
    )

    seen: set[str] = set()
    exported: list[tuple[str, str, float]] = []

    with out.open("wt", encoding="utf-8") as fh:
        idx = 1
        for ut in candidates:
            if ut.length < min_len:
                continue
            seq = ut.seq
            if dedup_rc:
                rc = revcomp(seq)
                if seq in seen or rc in seen:
                    continue
                seen.add(seq)
                seen.add(rc)

            name = f"{prefix}_{idx}"
            idx += 1
            fh.write(f">{name} len={len(seq)} cov={ut.cov:.2f}\n")
            if line_width > 0:
                for pos in range(0, len(seq), line_width):
                    fh.write(seq[pos : pos + line_width] + "\n")
            else:
                fh.write(seq + "\n")
            exported.append((name, seq, ut.cov))

    return exported
