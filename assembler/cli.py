"""Command-line interface for the superbubble genome assembler."""

from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

from assembler.graph import build_graph, compact_unitigs
from assembler.kmers import count_kmers, load_kmer_table
from assembler.simplify import export_fasta, simplify_graph


def compute_n50(lengths: list[int]) -> int:
    """Compute N50 from a list of contig lengths."""
    if not lengths:
        return 0
    sorted_lens = sorted(lengths, reverse=True)
    half = sum(sorted_lens) / 2.0
    acc = 0
    for ln in sorted_lens:
        acc += ln
        if acc >= half:
            return ln
    return sorted_lens[-1]


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="python -m assembler.cli",
        description="De Bruijn graph genome assembler with tip removal, Tour-Bus-lite, and superbubble resolution.",
    )
    parser.add_argument(
        "input",
        help="Input reads (FASTQ/FASTA, plain or .gz) or k-mer table (KMC/Jellyfish dump).",
    )
    parser.add_argument(
        "-o",
        "--output",
        required=True,
        help="Output contigs FASTA path.",
    )
    parser.add_argument(
        "--mode",
        choices=["A", "B", "C", "D", "a", "b", "c", "d"],
        default="C",
        help="Simplification mode: A (tips), B (+bubbles+tour-bus), C (+greedy superbubbles), D (+global MILP chains). Default: C.",
    )
    parser.add_argument(
        "--k",
        type=int,
        default=31,
        help="K-mer size (used when counting from reads). Default: 31.",
    )
    parser.add_argument(
        "--min-count",
        type=int,
        default=1,
        help="Minimum k-mer multiplicity threshold. Default: 1.",
    )
    parser.add_argument(
        "--format",
        choices=["auto", "reads", "kmc", "jellyfish"],
        default="auto",
        help="Input format: auto-detect, reads, kmc, or jellyfish. Default: auto.",
    )
    parser.add_argument(
        "--single-strand",
        action="store_true",
        help="Disable canonical k-mer counting / double-stranded graph expansion.",
    )
    parser.add_argument(
        "--min-contig-len",
        type=int,
        default=0,
        help="Minimum contig length to write to FASTA. Default: 0.",
    )
    parser.add_argument(
        "--max-rounds",
        type=int,
        default=5,
        help="Maximum simplification rounds. Default: 5.",
    )
    parser.add_argument(
        "--stats-json",
        default=None,
        help="Optional path to write assembly & simplification statistics JSON.",
    )
    return parser


def _detect_input_kind(path: str, fmt: str) -> str:
    if fmt != "auto":
        return fmt
    lower = path.lower()
    for ext in (".fq", ".fastq", ".fa", ".fasta", ".fna", ".fq.gz", ".fastq.gz", ".fa.gz", ".fasta.gz"):
        if lower.endswith(ext):
            return "reads"
    return "table"


def main(argv: list[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)

    input_kind = _detect_input_kind(args.input, args.format)
    canonical = not args.single_strand

    if input_kind == "reads":
        k = args.k
        kmers = count_kmers(
            args.input,
            k=k,
            min_count=args.min_count,
            canonical=canonical,
        )
    else:
        kmers, table_k = load_kmer_table(
            args.input,
            fmt="auto" if input_kind == "table" else input_kind,
            min_count=args.min_count,
        )
        k = table_k

    t0 = time.perf_counter()
    dbg = build_graph(kmers, k=k, double_stranded=canonical)
    ug = compact_unitigs(dbg)
    ug, stats = simplify_graph(ug, mode=args.mode.upper(), max_rounds=args.max_rounds)

    min_len = args.min_contig_len if args.min_contig_len > 0 else k
    exported = export_fasta(
        ug,
        output_path=args.output,
        min_len=min_len,
        dedup_rc=canonical,
    )
    elapsed_sec = round(time.perf_counter() - t0, 4)

    lengths = [len(seq) for _, seq, _ in exported]
    summary = {
        "input": str(Path(args.input)),
        "output": str(Path(args.output)),
        "k": k,
        "mode": stats.mode,
        "num_contigs": len(lengths),
        "total_bp": sum(lengths),
        "n50": compute_n50(lengths),
        "max_len": max(lengths, default=0),
        "runtime_sec": elapsed_sec,
        **stats.to_dict(),
    }

    if args.stats_json:
        stats_path = Path(args.stats_json)
        stats_path.parent.mkdir(parents=True, exist_ok=True)
        stats_path.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")

    print(
        f"[assembler] mode={summary['mode']} k={k} contigs={summary['num_contigs']} "
        f"total_bp={summary['total_bp']} N50={summary['n50']} time={elapsed_sec:.3f}s "
        f"(tips={stats.tips_removed}, simple={stats.simple_bubbles_popped}, "
        f"tourbus={stats.tour_bus_collapsed}, superbubbles={stats.superbubbles_resolved}, "
        f"milp_chains={stats.milp_chains_resolved})",
        file=sys.stderr,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
