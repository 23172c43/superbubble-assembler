"""Evaluate assembled contigs: N50/NG50, alignment, genome fraction, switch errors, and variant recall."""

from __future__ import annotations

import argparse
import csv
import json
import shutil
import subprocess
import tempfile
from pathlib import Path

from assembler.kmers import iter_reads, revcomp


def compute_contiguity(lengths: list[int], ref_len: int = 0) -> dict[str, int | float]:
    """Compute N50, NG50, N90, L50, auN, total_bp, and contig counts."""
    if not lengths:
        return {
            "num_contigs": 0,
            "total_bp": 0,
            "min_len": 0,
            "max_len": 0,
            "n50": 0,
            "ng50": 0,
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

    ng50 = 0
    if ref_len > 0 and total >= ref_len * 0.5:
        acc_g = 0
        for ln in s:
            acc_g += ln
            if acc_g >= ref_len * 0.5:
                ng50 = ln
                break

    aun = sum(ln * ln for ln in s) / total if total > 0 else 0.0
    return {
        "num_contigs": len(s),
        "total_bp": total,
        "min_len": s[-1],
        "max_len": s[0],
        "n50": n50,
        "ng50": ng50,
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
                diag_hits: dict[int, list[tuple[int, int]]] = {}
                step = max(1, seed_k // 2)
                for qpos in range(0, clen - seed_k + 1, step):
                    km = qseq[qpos : qpos + seed_k]
                    for tpos in idx.get(km, ()):
                        diag = tpos - qpos
                        bucket = round(diag / 8) * 8
                        diag_hits.setdefault(bucket, []).append((qpos, tpos))

                if not diag_hits:
                    continue
                best_bucket = max(diag_hits.values(), key=len)
                qmin = min(q for q, _ in best_bucket)
                qmax = max(q for q, _ in best_bucket) + seed_k
                tmin = min(t for _, t in best_bucket)
                tmax = max(t for _, t in best_bucket) + seed_k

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
    """Align contigs to a reference and compute coverage, identity, and split misassemblies."""
    ref_seqs = dict(iter_reads(ref_fa))
    contig_seqs = dict(iter_reads(contigs_fa))
    if not ref_seqs or not contig_seqs:
        return (
            "none",
            {"ref_coverage": 0.0, "covered_bp": 0, "ref_bp": 0, "identity": 0.0, "num_alignments": 0, "split_misassemblies": 0},
        )

    has_mm2 = use_minimap2 and shutil.which("minimap2") is not None
    if has_mm2:
        aligner = "minimap2"
        records = _align_with_minimap2(ref_fa, contigs_fa)
    else:
        aligner = "python_fallback"
        records = _align_python_fallback(ref_seqs, contig_seqs)

    intervals_by_ref: dict[str, list[tuple[int, int]]] = {r: [] for r in ref_seqs}
    alns_by_contig: dict[str, list[dict]] = {}
    total_matches = 0
    total_alen = 0
    for rec in records:
        tname = rec["tname"]
        if tname in intervals_by_ref:
            intervals_by_ref[tname].append((rec["tstart"], rec["tend"]))
        alns_by_contig.setdefault(rec["qname"], []).append(rec)
        total_matches += rec["matches"]
        total_alen += rec["alen"]

    split_misassemblies = 0
    for recs in alns_by_contig.values():
        if len(recs) > 1:
            split_misassemblies += len(recs) - 1

    total_ref_bp = sum(len(s) for s in ref_seqs.values())
    covered_bp = sum(_merge_intervals(ivs) for ivs in intervals_by_ref.values())
    ref_cov = (covered_bp / total_ref_bp) if total_ref_bp > 0 else 0.0
    identity = (total_matches / total_alen) if total_alen > 0 else 0.0

    return (
        aligner,
        {
            "ref_coverage": round(ref_cov, 4),
            "covered_bp": covered_bp,
            "ref_bp": total_ref_bp,
            "identity": round(identity, 4),
            "num_alignments": len(records),
            "split_misassemblies": split_misassemblies,
        },
    )


def evaluate_variants(truth_tsv: Path, contigs_fa: Path) -> dict[str, int | float]:
    """Evaluate variant recall and chimeric switch errors across contigs."""
    contig_records = list(iter_reads(contigs_fa))
    contig_seqs = [seq for _, seq in contig_records]
    contig_rcs = [revcomp(seq) for seq in contig_seqs]

    rows: list[dict[str, str]] = []
    with truth_tsv.open("rt", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))

    total = len(rows)
    hap1_hits = 0
    hap2_hits = 0
    any_hits = 0
    both_hits = 0

    for row in rows:
        ctx1 = row["hap1_context"].upper()
        ctx2 = row["hap2_context"].upper()
        h1_ok = any(ctx1 in s or ctx1 in rc for s, rc in zip(contig_seqs, contig_rcs))
        h2_ok = any(ctx2 in s or ctx2 in rc for s, rc in zip(contig_seqs, contig_rcs))
        if h1_ok:
            hap1_hits += 1
        if h2_ok:
            hap2_hits += 1
        if h1_ok or h2_ok:
            any_hits += 1
        if h1_ok and h2_ok:
            both_hits += 1

    # Detect switch errors along each contig (allele switches between hap1 & hap2)
    switch_errors = 0
    chimeric_contigs = 0
    for cseq, crc in zip(contig_seqs, contig_rcs):
        # Test best orientation of contig (fewest switches / most hits)
        best_switches: int | None = None
        for oriented in (cseq, crc):
            events: list[tuple[int, str]] = []
            for row in rows:
                ctx1 = row["hap1_context"].upper()
                ctx2 = row["hap2_context"].upper()
                if ctx1 == ctx2:
                    continue
                p1 = oriented.find(ctx1)
                p2 = oriented.find(ctx2)
                if p1 != -1 and p2 == -1:
                    events.append((p1, "hap1"))
                elif p2 != -1 and p1 == -1:
                    events.append((p2, "hap2"))
            events.sort()
            sw = sum(
                1
                for idx in range(1, len(events))
                if events[idx][1] != events[idx - 1][1]
            )
            if best_switches is None or sw < best_switches:
                best_switches = sw
        if best_switches and best_switches > 0:
            switch_errors += best_switches
            chimeric_contigs += 1

    return {
        "total_variants": total,
        "hap1_variants_matched": hap1_hits,
        "hap2_variants_matched": hap2_hits,
        "any_allele_matched": any_hits,
        "both_alleles_matched": both_hits,
        "variant_recall": round((any_hits / total) if total > 0 else 1.0, 4),
        "both_alleles_recall": round((both_hits / total) if total > 0 else 1.0, 4),
        "switch_errors": switch_errors,
        "chimeric_contigs": chimeric_contigs,
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Evaluate assembled contigs against haplotypes & truth variants.")
    parser.add_argument("--contigs", required=True, help="Assembled contigs FASTA.")
    parser.add_argument("--hap1", required=True, help="Haplotype 1 FASTA.")
    parser.add_argument("--hap2", required=True, help="Haplotype 2 FASTA.")
    parser.add_argument("--truth", required=True, help="Truth variants TSV (truth_variants.tsv).")
    parser.add_argument("--label", default="C", help="Mode/run label (e.g. A, B, C, D). Default: C.")
    parser.add_argument("--stats-json", default=None, help="Optional assembler stats JSON for runtime/MILP counts.")
    parser.add_argument("--json-out", default=None, help="Optional output JSON report path.")
    parser.add_argument("--tsv-append", default=None, help="Optional summary TSV path to append a row.")
    args = parser.parse_args(argv)

    contigs_fa = Path(args.contigs)
    hap1_fa = Path(args.hap1)
    hap2_fa = Path(args.hap2)
    truth_tsv = Path(args.truth)

    hap1_seqs = dict(iter_reads(hap1_fa))
    hap2_seqs = dict(iter_reads(hap2_fa))
    hap1_len = sum(len(s) for s in hap1_seqs.values())
    same_hap = list(hap1_seqs.values()) == list(hap2_seqs.values())

    lengths = [len(seq) for _, seq in iter_reads(contigs_fa)]
    stats = compute_contiguity(lengths, ref_len=hap1_len)
    aligner1, aln1 = evaluate_alignment(hap1_fa, contigs_fa)
    _, aln2 = evaluate_alignment(hap2_fa, contigs_fa)
    var_metrics = evaluate_variants(truth_tsv, contigs_fa)

    if same_hap:
        genome_fraction = aln1["ref_coverage"]
    else:
        tot_cov = int(aln1["covered_bp"]) + int(aln2["covered_bp"])
        tot_ref = int(aln1["ref_bp"]) + int(aln2["ref_bp"])
        genome_fraction = round((tot_cov / tot_ref) if tot_ref > 0 else 0.0, 4)

    runtime_sec = 0.0
    milp_chains_resolved = 0
    if args.stats_json and Path(args.stats_json).exists():
        sdata = json.loads(Path(args.stats_json).read_text(encoding="utf-8"))
        runtime_sec = float(sdata.get("runtime_sec", 0.0))
        milp_chains_resolved = int(sdata.get("milp_chains_resolved", 0))

    misassemblies = int(var_metrics["switch_errors"]) + int(aln1["split_misassemblies"])

    report = {
        "label": args.label,
        "aligner": aligner1,
        **stats,
        "hap1_coverage": aln1["ref_coverage"],
        "hap1_identity": aln1["identity"],
        "hap2_coverage": aln2["ref_coverage"],
        "hap2_identity": aln2["identity"],
        "genome_fraction": genome_fraction,
        **var_metrics,
        "misassemblies": misassemblies,
        "runtime_sec": runtime_sec,
        "milp_chains_resolved": milp_chains_resolved,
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
        f"total_bp={report['total_bp']} N50={report['n50']} NG50={report['ng50']} "
        f"genome_frac={report['genome_fraction']:.2%} switch_err={report['switch_errors']} "
        f"both_alleles={report['both_alleles_recall']:.2%} time={runtime_sec:.3f}s"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
