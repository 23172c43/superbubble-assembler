"""Evaluate assembled contigs: N50, minimap2 alignment (with Python fallback), and variant recall."""

from __future__ import annotations

import argparse
import csv
import json
import shutil
import subprocess
import tempfile
from pathlib import Path

from assembler.kmers import iter_reads, revcomp


def compute_contiguity(lengths: list[int]) -> dict[str, int | float]:
    """Compute N50, N90, L50, auN, total_bp, and contig counts."""
    if not lengths:
        return {
            "num_contigs": 0,
            "total_bp": 0,
            "min_len": 0,
            "max_len": 0,
            "n50": 0,
            "n90": 0,
            "l50": 0,
            "aun": 0.0,
        }
    s = sorted(lengths, reverse=True)
    total = sum(s)
    n50 = n90 = s[-1]
    l50 = len(s)
    acc = 0
    got_n50 = False
    for idx, ln in enumerate(s, 1):
        acc += ln
        if not got_n50 and acc >= total * 0.5:
            n50 = ln
            l50 = idx
            got_n50 = True
        if acc >= total * 0.9:
            n90 = ln
            break
    aun = sum(ln * ln for ln in s) / total if total > 0 else 0.0
    return {
        "num_contigs": len(s),
        "total_bp": total,
        "min_len": s[-1],
        "max_len": s[0],
        "n50": n50,
        "n90": n90,
        "l50": l50,
        "aun": round(aun, 2),
    }


def _merge_intervals(intervals: list[tuple[int, int]]) -> int:
    """Return total covered bases for a list of half-open [start, end) intervals."""
    if not intervals:
        return 0
    sorted_iv = sorted(intervals)
    cur_s, cur_e = sorted_iv[0]
    total = 0
    for s, e in sorted_iv[1:]:
        if s <= cur_e:
            cur_e = max(cur_e, e)
        else:
            total += cur_e - cur_s
            cur_s, cur_e = s, e
    total += cur_e - cur_s
    return total


def _align_with_minimap2(ref_fa: Path, contigs_fa: Path) -> list[dict]:
    """Run minimap2 and parse PAF records."""
    with tempfile.NamedTemporaryFile(suffix=".paf", delete=False) as tf:
        paf_path = Path(tf.name)
    try:
        cmd = ["minimap2", "-x", "asm5", "-c", "--secondary=no", str(ref_fa), str(contigs_fa)]
        proc = subprocess.run(cmd, capture_output=True, text=True, check=True)
        paf_path.write_text(proc.stdout, encoding="utf-8")
        records: list[dict] = []
        for line in proc.stdout.splitlines():
            if not line.strip():
                continue
            parts = line.split("\t")
            if len(parts) < 12:
                continue
            records.append(
                {
                    "qname": parts[0],
                    "qlen": int(parts[1]),
                    "qstart": int(parts[2]),
                    "qend": int(parts[3]),
                    "strand": parts[4],
                    "tname": parts[5],
                    "tlen": int(parts[6]),
                    "tstart": int(parts[7]),
                    "tend": int(parts[8]),
                    "matches": int(parts[9]),
                    "alen": int(parts[10]),
                    "mapq": int(parts[11]),
                }
            )
        return records
    finally:
        paf_path.unlink(missing_ok=True)


def _align_python_fallback(
    ref_seqs: dict[str, str],
    contig_seqs: dict[str, str],
    seed_k: int = 21,
) -> list[dict]:
    """Pure-Python exact-anchor alignment fallback when minimap2 is unavailable."""
    # Build seed index for each reference
    ref_index: dict[str, dict[str, list[int]]] = {}
    for rname, rseq in ref_seqs.items():
        idx: dict[str, list[int]] = {}
        for i in range(0, max(0, len(rseq) - seed_k + 1)):
            km = rseq[i : i + seed_k]
            idx.setdefault(km, []).append(i)
        ref_index[rname] = idx

    records: list[dict] = []
    for cname, cseq in contig_seqs.items():
        clen = len(cseq)
        if clen < seed_k:
            continue
        for rname, rseq in ref_seqs.items():
            idx = ref_index[rname]
            rlen = len(rseq)
            best_hit: dict | None = None

            for strand, qseq in (("+", cseq), ("-", revcomp(cseq))):
                # Cluster anchor hits by diagonal offset (tpos - qpos)
                diag_hits: dict[int, list[tuple[int, int]]] = {}
                step = max(1, seed_k // 2)
                for qpos in range(0, clen - seed_k + 1, step):
                    km = qseq[qpos : qpos + seed_k]
                    for tpos in idx.get(km, ()):
                        diag = tpos - qpos
                        # Bucket nearby diagonals (tolerance +-8bp for small indels)
                        bucket = round(diag / 8) * 8
                        diag_hits.setdefault(bucket, []).append((qpos, tpos))

                if not diag_hits:
                    continue
                # Pick strongest diagonal cluster
                best_bucket = max(diag_hits.values(), key=len)
                qmin = min(q for q, _ in best_bucket)
                qmax = max(q for q, _ in best_bucket) + seed_k
                tmin = min(t for _, t in best_bucket)
                tmax = max(t for _, t in best_bucket) + seed_k

                # Extend left/right up to contig boundaries using mismatch tolerance
                while qmin > 0 and tmin > 0 and qseq[qmin - 1] == rseq[tmin - 1]:
                    qmin -= 1
                    tmin -= 1
                while qmax < clen and tmax < rlen and qseq[qmax] == rseq[tmax]:
                    qmax += 1
                    tmax += 1

                alen = max(qmax - qmin, tmax - tmin)
                matches = min(alen, len(best_bucket) * step + seed_k)
                matches = max(matches, int(0.95 * min(qmax - qmin, tmax - tmin)))
                rec = {
                    "qname": cname,
                    "qlen": clen,
                    "qstart": qmin,
                    "qend": qmax,
                    "strand": strand,
                    "tname": rname,
                    "tlen": rlen,
                    "tstart": tmin,
                    "tend": tmax,
                    "matches": matches,
                    "alen": alen,
                    "mapq": 60,
                }
                if best_hit is None or rec["alen"] > best_hit["alen"]:
                    best_hit = rec

            if best_hit is not None:
                records.append(best_hit)

    return records


def evaluate_alignment(
    ref_fa: Path,
    contigs_fa: Path,
    use_minimap2: bool = True,
) -> tuple[str, dict[str, float | int]]:
    """Align contigs to a single haplotype reference and compute coverage & identity."""
    ref_seqs = dict(iter_reads(ref_fa))
    contig_seqs = dict(iter_reads(contigs_fa))
    if not ref_seqs or not contig_seqs:
        return ("none", {"ref_coverage": 0.0, "identity": 0.0, "num_alignments": 0})

    has_mm2 = use_minimap2 and shutil.which("minimap2") is not None
    if has_mm2:
        aligner = "minimap2"
        records = _align_with_minimap2(ref_fa, contigs_fa)
    else:
        aligner = "python_fallback"
        records = _align_python_fallback(ref_seqs, contig_seqs)

    intervals_by_ref: dict[str, list[tuple[int, int]]] = {r: [] for r in ref_seqs}
    total_matches = 0
    total_alen = 0
    for rec in records:
        tname = rec["tname"]
        if tname in intervals_by_ref:
            intervals_by_ref[tname].append((rec["tstart"], rec["tend"]))
        total_matches += rec["matches"]
        total_alen += rec["alen"]

    total_ref_bp = sum(len(s) for s in ref_seqs.values())
    covered_bp = sum(_merge_intervals(ivs) for ivs in intervals_by_ref.values())
    ref_cov = (covered_bp / total_ref_bp) if total_ref_bp > 0 else 0.0
    identity = (total_matches / total_alen) if total_alen > 0 else 0.0

    return (
        aligner,
        {
            "ref_coverage": round(ref_cov, 4),
            "identity": round(identity, 4),
            "num_alignments": len(records),
        },
    )


def evaluate_variants(truth_tsv: Path, contigs_fa: Path) -> dict[str, int | float]:
    """Check how many truth variant contexts (hap1/hap2 alleles) are present in assembled contigs."""
    contig_seqs = [seq for _, seq in iter_reads(contigs_fa)]
    contig_rcs = [revcomp(seq) for seq in contig_seqs]
    searchable = contig_seqs + contig_rcs

    def _present(ctx: str) -> bool:
        return any(ctx in seq for seq in searchable)

    total = 0
    hap1_hits = 0
    hap2_hits = 0
    any_hits = 0
    both_hits = 0

    with truth_tsv.open("rt", encoding="utf-8") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        for row in reader:
            total += 1
            h1_ok = _present(row["hap1_context"].upper())
            h2_ok = _present(row["hap2_context"].upper())
            if h1_ok:
                hap1_hits += 1
            if h2_ok:
                hap2_hits += 1
            if h1_ok or h2_ok:
                any_hits += 1
            if h1_ok and h2_ok:
                both_hits += 1

    return {
        "total_variants": total,
        "hap1_variants_matched": hap1_hits,
        "hap2_variants_matched": hap2_hits,
        "any_allele_matched": any_hits,
        "both_alleles_matched": both_hits,
        "variant_recall": round((any_hits / total) if total > 0 else 0.0, 4),
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Evaluate assembled contigs against haplotypes & truth variants.")
    parser.add_argument("--contigs", required=True, help="Assembled contigs FASTA.")
    parser.add_argument("--hap1", required=True, help="Haplotype 1 FASTA.")
    parser.add_argument("--hap2", required=True, help="Haplotype 2 FASTA.")
    parser.add_argument("--truth", required=True, help="Truth variants TSV (truth_variants.tsv).")
    parser.add_argument("--label", default="C", help="Mode/run label (e.g. A, B, C). Default: C.")
    parser.add_argument("--json-out", default=None, help="Optional output JSON report path.")
    parser.add_argument("--tsv-append", default=None, help="Optional summary TSV path to append a row.")
    args = parser.parse_args(argv)

    contigs_fa = Path(args.contigs)
    hap1_fa = Path(args.hap1)
    hap2_fa = Path(args.hap2)
    truth_tsv = Path(args.truth)

    lengths = [len(seq) for _, seq in iter_reads(contigs_fa)]
    stats = compute_contiguity(lengths)
    aligner1, aln1 = evaluate_alignment(hap1_fa, contigs_fa)
    _, aln2 = evaluate_alignment(hap2_fa, contigs_fa)
    var_metrics = evaluate_variants(truth_tsv, contigs_fa)

    report = {
        "label": args.label,
        "aligner": aligner1,
        **stats,
        "hap1_coverage": aln1["ref_coverage"],
        "hap1_identity": aln1["identity"],
        "hap2_coverage": aln2["ref_coverage"],
        "hap2_identity": aln2["identity"],
        **var_metrics,
    }

    if args.json_out:
        jp = Path(args.json_out)
        jp.parent.mkdir(parents=True, exist_ok=True)
        jp.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")

    if args.tsv_append:
        tp = Path(args.tsv_append)
        tp.parent.mkdir(parents=True, exist_ok=True)
        cols = list(report.keys())
        write_header = not tp.exists() or tp.stat().st_size == 0
        with tp.open("at", encoding="utf-8") as fh:
            if write_header:
                fh.write("\t".join(cols) + "\n")
            fh.write("\t".join(str(report[c]) for c in cols) + "\n")

    print(
        f"[evaluate:{args.label}] aligner={aligner1} contigs={report['num_contigs']} "
        f"total_bp={report['total_bp']} N50={report['n50']} "
        f"hap1_cov={report['hap1_coverage']:.2%} hap2_cov={report['hap2_coverage']:.2%} "
        f"var_recall={report['variant_recall']:.2%}"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
