"""Simulate genomes (diploid, repeats, metagenome), truth_variants.tsv, and FASTQ reads."""

from __future__ import annotations

import argparse
import random
from pathlib import Path

from assembler.kmers import revcomp

BASES = ("A", "C", "G", "T")


def _random_seq(rng: random.Random, length: int) -> str:
    return "".join(rng.choice(BASES) for _ in range(length))


def _mutate_base(rng: random.Random, base: str) -> str:
    choices = [b for b in BASES if b != base]
    return rng.choice(choices)


def _derive_haplotype_and_variants(
    hap1: str,
    rng: random.Random,
    snp_rate: float = 0.008,
    indel_rate: float = 0.001,
    complex_rate: float = 0.0008,
    flank: int = 20,
) -> tuple[str, list[dict[str, str | int]]]:
    """Mutate `hap1` into a second haplotype/strain and return `(hap2, variants)`."""
    length = len(hap1)
    hap2_parts: list[str] = []
    variants: list[dict[str, str | int]] = []

    i = 100
    last_i = 0
    hap2_len = 0

    while i < length - 120:
        r = rng.random()
        if r < complex_rate:
            span = rng.randint(12, 24)
            ref_sub = hap1[i : i + span]
            if rng.random() < 0.5:
                alt_chars = list(ref_sub)
                for p in (0, len(alt_chars) // 2, len(alt_chars) - 1):
                    alt_chars[p] = _mutate_base(rng, alt_chars[p])
                alt_sub = "".join(alt_chars)
            else:
                alt_sub = _random_seq(rng, rng.randint(6, 18))
            vtype = "COMPLEX"
            step = span
        elif r < complex_rate + indel_rate:
            if rng.random() < 0.5:
                del_len = rng.randint(1, 5)
                ref_sub = hap1[i : i + 1 + del_len]
                alt_sub = hap1[i]
                vtype = "DEL"
                step = 1 + del_len
            else:
                ins_seq = _random_seq(rng, rng.randint(1, 5))
                ref_sub = hap1[i]
                alt_sub = hap1[i] + ins_seq
                vtype = "INS"
                step = 1
        elif r < complex_rate + indel_rate + snp_rate:
            ref_sub = hap1[i]
            alt_sub = _mutate_base(rng, ref_sub)
            vtype = "SNP"
            step = 1
        else:
            i += 1
            continue

        unchanged = hap1[last_i:i]
        hap2_parts.append(unchanged)
        hap2_len += len(unchanged)

        pos_hap1 = i
        pos_hap2 = hap2_len
        hap2_parts.append(alt_sub)
        hap2_len += len(alt_sub)

        left_ctx = hap1[max(0, i - flank) : i]
        right_ctx = hap1[i + step : min(length, i + step + flank)]
        variants.append(
            {
                "chrom": "chr1",
                "pos_hap1": pos_hap1,
                "pos_hap2": pos_hap2,
                "type": vtype,
                "ref_allele": ref_sub,
                "alt_allele": alt_sub,
                "hap1_context": left_ctx + ref_sub + right_ctx,
                "hap2_context": left_ctx + alt_sub + right_ctx,
            }
        )

        last_i = i + step
        i = last_i + rng.randint(35, 65)

    hap2_parts.append(hap1[last_i:])
    return "".join(hap2_parts), variants


def generate_diploid_haplotypes(
    length: int = 12000,
    snp_rate: float = 0.008,
    indel_rate: float = 0.0012,
    complex_rate: float = 0.0008,
    seed: int = 42,
    flank: int = 20,
) -> tuple[str, str, list[dict[str, str | int]]]:
    """Scenario 2: Diploid genome (hap1, hap2) with SNPs, indels, and complex loci."""
    rng = random.Random(seed)
    hap1 = _random_seq(rng, length)
    hap2, variants = _derive_haplotype_and_variants(
        hap1,
        rng,
        snp_rate=snp_rate,
        indel_rate=indel_rate,
        complex_rate=complex_rate,
        flank=flank,
    )
    return hap1, hap2, variants


def generate_repeat_genome(
    length: int = 12000,
    seed: int = 42,
) -> tuple[str, str, list[dict[str, str | int]]]:
    """Scenario 1: Haploid genome with tandem & interspersed repeats (2x-3x copies)."""
    rng = random.Random(seed)
    rep1 = _random_seq(rng, 180)
    rep2 = _random_seq(rng, 220)
    # Near-identical repeat copy with 1 internal SNP to create a repeat superbubble
    rep2_var_chars = list(rep2)
    rep2_var_chars[len(rep2) // 2] = _mutate_base(rng, rep2_var_chars[len(rep2) // 2])
    rep2_var = "".join(rep2_var_chars)

    seg_len = max(400, (length - (2 * len(rep1) + 3 * len(rep2))) // 5)
    parts = [
        _random_seq(rng, seg_len),
        rep1,
        rep1,  # tandem 2-copy repeat
        _random_seq(rng, seg_len),
        rep2,  # interspersed copy 1
        _random_seq(rng, seg_len),
        rep2_var,  # interspersed copy 2 with 1 SNP
        _random_seq(rng, seg_len),
        rep2,  # interspersed copy 3
        _random_seq(rng, seg_len),
    ]
    genome = "".join(parts)
    # Single haploid reference -> hap2 == hap1, no diploid variants
    return genome, genome, []


def generate_metagenome(
    length: int = 10000,
    snp_rate: float = 0.015,
    indel_rate: float = 0.002,
    complex_rate: float = 0.001,
    seed: int = 42,
    flank: int = 20,
) -> tuple[str, str, list[dict[str, str | int]]]:
    """Scenario 3: Closely related strain mixture (strain1, strain2) with shared backbones."""
    rng = random.Random(seed)
    strain1 = _random_seq(rng, length)
    strain2, variants = _derive_haplotype_and_variants(
        strain1,
        rng,
        snp_rate=snp_rate,
        indel_rate=indel_rate,
        complex_rate=complex_rate,
        flank=flank,
    )
    return strain1, strain2, variants


def simulate_reads(
    hap1: str,
    hap2: str,
    coverage: float = 30.0,
    read_len: int = 125,
    error_rate: float = 0.004,
    seed: int = 42,
    hap1_share: float = 0.50,
) -> list[tuple[str, str, str]]:
    """Simulate noisy forward/reverse-complement reads from one or two haplotypes/strains."""
    rng = random.Random(seed + 1000)
    reads: list[tuple[str, str, str]] = []

    if hap1 == hap2:
        sources = [("hap1", hap1, coverage)]
    else:
        sources = [
            ("hap1", hap1, coverage * hap1_share),
            ("hap2", hap2, coverage * (1.0 - hap1_share)),
        ]

    read_id = 0
    for hap_name, seq, cov in sources:
        n = len(seq)
        if n < read_len or cov <= 0:
            continue
        num_reads = max(1, int(round((n * cov) / read_len)))
        for _ in range(num_reads):
            start = rng.randint(0, n - read_len)
            frag = seq[start : start + read_len]
            if rng.random() < 0.5:
                frag = revcomp(frag)
            if error_rate > 0:
                chars = list(frag)
                for idx, ch in enumerate(chars):
                    if rng.random() < error_rate:
                        chars[idx] = _mutate_base(rng, ch)
                frag = "".join(chars)
            qual = "I" * len(frag)
            reads.append((f"r{read_id}_{hap_name}", frag, qual))
            read_id += 1

    rng.shuffle(reads)
    return reads


def write_fasta(path: Path, header: str, seq: str, width: int = 80) -> None:
    with path.open("wt", encoding="utf-8") as fh:
        fh.write(f">{header}\n")
        for i in range(0, len(seq), width):
            fh.write(seq[i : i + width] + "\n")


def write_truth_tsv(path: Path, variants: list[dict[str, str | int]]) -> None:
    cols = [
        "chrom",
        "pos_hap1",
        "pos_hap2",
        "type",
        "ref_allele",
        "alt_allele",
        "hap1_context",
        "hap2_context",
    ]
    with path.open("wt", encoding="utf-8") as fh:
        fh.write("\t".join(cols) + "\n")
        for v in variants:
            fh.write("\t".join(str(v[c]) for c in cols) + "\n")


def write_fastq(path: Path, reads: list[tuple[str, str, str]]) -> None:
    with path.open("wt", encoding="utf-8") as fh:
        for name, seq, qual in reads:
            fh.write(f"@{name}\n{seq}\n+\n{qual}\n")


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Simulate genome scenarios and reads for benchmarking.")
    parser.add_argument("-o", "--out-dir", default="bench/out", help="Output directory. Default: bench/out.")
    parser.add_argument(
        "--scenario",
        choices=["diploid", "repeats", "metagenome"],
        default="diploid",
        help="Simulation scenario: diploid, repeats, or metagenome. Default: diploid.",
    )
    parser.add_argument("--length", type=int, default=12000, help="Primary genome length in bp. Default: 12000.")
    parser.add_argument("--coverage", type=float, default=36.0, help="Total sequencing coverage. Default: 36.")
    parser.add_argument("--hap1-share", type=float, default=None, help="Fraction of coverage on hap1/strain1.")
    parser.add_argument("--snp-rate", type=float, default=0.008, help="SNP rate for diploid/metagenome. Default: 0.008.")
    parser.add_argument("--read-len", type=int, default=125, help="Simulated read length. Default: 125.")
    parser.add_argument("--error-rate", type=float, default=0.004, help="Per-base substitution error rate. Default: 0.004.")
    parser.add_argument("--seed", type=int, default=42, help="Random seed. Default: 42.")
    args = parser.parse_args(argv)

    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    if args.scenario == "repeats":
        hap1, hap2, variants = generate_repeat_genome(length=args.length, seed=args.seed)
        share = 1.0 if args.hap1_share is None else args.hap1_share
    elif args.scenario == "metagenome":
        hap1, hap2, variants = generate_metagenome(length=args.length, snp_rate=max(args.snp_rate, 0.012), seed=args.seed)
        share = 0.67 if args.hap1_share is None else args.hap1_share
    else:
        hap1, hap2, variants = generate_diploid_haplotypes(length=args.length, snp_rate=args.snp_rate, seed=args.seed)
        share = 0.50 if args.hap1_share is None else args.hap1_share

    reads = simulate_reads(
        hap1,
        hap2,
        coverage=args.coverage,
        read_len=args.read_len,
        error_rate=args.error_rate,
        seed=args.seed,
        hap1_share=share,
    )

    write_fasta(out_dir / "hap1.fa", "hap1", hap1)
    write_fasta(out_dir / "hap2.fa", "hap2", hap2)
    write_truth_tsv(out_dir / "truth_variants.tsv", variants)
    write_fastq(out_dir / "reads.fq", reads)

    print(
        f"[simulate:{args.scenario}] hap1={len(hap1)}bp hap2={len(hap2)}bp "
        f"variants={len(variants)} reads={len(reads)} share={share:.2f} -> {out_dir}"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
