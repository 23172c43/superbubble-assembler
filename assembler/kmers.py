"""K-mer counting and KMC / Jellyfish count-table readers."""

from __future__ import annotations

import gzip
from collections import Counter
from pathlib import Path
from typing import Iterator

_COMPLEMENT = str.maketrans("ACGTacgtNn", "TGCAtgcaNn")
_VALID_BASES = frozenset("ACGT")


def revcomp(seq: str) -> str:
    """Return the reverse complement of a DNA sequence."""
    return seq.translate(_COMPLEMENT)[::-1]


def canonical_kmer(kmer: str) -> str:
    """Return the lexicographically smaller of a k-mer and its reverse complement."""
    rc = revcomp(kmer)
    return kmer if kmer <= rc else rc


def _open_text(path: str | Path):
    p = Path(path)
    if p.suffix == ".gz":
        return gzip.open(p, "rt", encoding="utf-8")
    return p.open("rt", encoding="utf-8")


def iter_reads(path: str | Path) -> Iterator[tuple[str, str]]:
    """Yield (read_name, sequence) records from a FASTA or FASTQ file (plain or .gz)."""
    with _open_text(path) as fh:
        first_line = ""
        for line in fh:
            stripped = line.strip()
            if stripped:
                first_line = stripped
                break
        if not first_line:
            return

        if first_line.startswith("@"):
            # FASTQ format: 4 lines per record
            name = first_line[1:].split()[0]
            seq_line = fh.readline().strip()
            fh.readline()  # '+'
            fh.readline()  # qualities
            yield name, seq_line.upper()

            while True:
                header = fh.readline()
                if not header:
                    break
                header = header.strip()
                if not header:
                    continue
                seq = fh.readline().strip()
                fh.readline()
                fh.readline()
                yield header[1:].split()[0], seq.upper()
        elif first_line.startswith(">"):
            # FASTA format: multi-line sequences supported
            name = first_line[1:].split()[0]
            chunks: list[str] = []
            for line in fh:
                s = line.strip()
                if not s:
                    continue
                if s.startswith(">"):
                    yield name, "".join(chunks).upper()
                    name = s[1:].split()[0]
                    chunks = []
                else:
                    chunks.append(s)
            yield name, "".join(chunks).upper()
        else:
            raise ValueError(f"Unrecognized sequence file format in {path!r}: starts with {first_line[:20]!r}")


def count_kmers(
    reads_path: str | Path,
    k: int,
    min_count: int = 1,
    canonical: bool = False,
) -> dict[str, int]:
    """COUNT-KMERS: Count valid A/C/G/T k-mers in a FASTA/FASTQ file."""
    if k < 2:
        raise ValueError(f"k must be >= 2, got {k}")
    counts: Counter[str] = Counter()
    for _, seq in iter_reads(reads_path):
        n = len(seq)
        if n < k:
            continue
        for i in range(n - k + 1):
            km = seq[i : i + k]
            if not set(km).issubset(_VALID_BASES):
                continue
            if canonical:
                km = canonical_kmer(km)
            counts[km] += 1

    if min_count > 1:
        return {km: c for km, c in counts.items() if c >= min_count}
    return dict(counts)


def _parse_columnar_table(path: str | Path, min_count: int = 1) -> tuple[dict[str, int], int]:
    """Parse `<kmer> <count>` or `<kmer>\\t<count>` lines (KMC dump or `jellyfish dump -c`)."""
    counts: dict[str, int] = {}
    k: int | None = None
    with _open_text(path) as fh:
        for lineno, raw in enumerate(fh, 1):
            line = raw.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split()
            if len(parts) < 2:
                raise ValueError(f"Invalid k-mer table line {lineno} in {path!r}: {line!r}")
            km = parts[0].upper()
            try:
                cnt = int(parts[1])
            except ValueError as exc:
                raise ValueError(f"Invalid count on line {lineno} in {path!r}: {parts[1]!r}") from exc
            if not set(km).issubset(_VALID_BASES):
                raise ValueError(f"Invalid bases in k-mer on line {lineno}: {km!r}")
            if k is None:
                k = len(km)
            elif len(km) != k:
                raise ValueError(f"Inconsistent k-mer length on line {lineno}: expected {k}, got {len(km)}")
            if cnt >= min_count:
                counts[km] = counts.get(km, 0) + cnt
    if k is None:
        raise ValueError(f"Empty k-mer table: {path!r}")
    return counts, k


def read_kmc_table(path: str | Path, min_count: int = 1) -> tuple[dict[str, int], int]:
    """Read a KMC text dump table (`<kmer>\\t<count>`)."""
    return _parse_columnar_table(path, min_count=min_count)


def read_jellyfish_table(path: str | Path, min_count: int = 1) -> tuple[dict[str, int], int]:
    """Read a Jellyfish dump table (supports both `-c` columnar and FASTA `>count\\nkmer` formats)."""
    with _open_text(path) as fh:
        first_line = ""
        for line in fh:
            s = line.strip()
            if s:
                first_line = s
                break
    if not first_line:
        raise ValueError(f"Empty Jellyfish table: {path!r}")

    if not first_line.startswith(">"):
        return _parse_columnar_table(path, min_count=min_count)

    counts: dict[str, int] = {}
    k: int | None = None
    with _open_text(path) as fh:
        pending_count: int | None = None
        for lineno, raw in enumerate(fh, 1):
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                try:
                    pending_count = int(line[1:].strip())
                except ValueError as exc:
                    raise ValueError(f"Invalid Jellyfish FASTA count on line {lineno}: {line!r}") from exc
            else:
                if pending_count is None:
                    raise ValueError(f"Missing count header before line {lineno} in {path!r}")
                km = line.upper()
                if not set(km).issubset(_VALID_BASES):
                    raise ValueError(f"Invalid bases in k-mer on line {lineno}: {km!r}")
                if k is None:
                    k = len(km)
                elif len(km) != k:
                    raise ValueError(f"Inconsistent k-mer length on line {lineno}: expected {k}, got {len(km)}")
                if pending_count >= min_count:
                    counts[km] = counts.get(km, 0) + pending_count
                pending_count = None
    if k is None:
        raise ValueError(f"Empty Jellyfish table: {path!r}")
    return counts, k


def load_kmer_table(
    path: str | Path,
    fmt: str = "auto",
    min_count: int = 1,
) -> tuple[dict[str, int], int]:
    """Load a KMC or Jellyfish k-mer count table, returning `(counts, k)`."""
    fmt_norm = fmt.lower()
    if fmt_norm == "kmc":
        return read_kmc_table(path, min_count=min_count)
    if fmt_norm == "jellyfish":
        return read_jellyfish_table(path, min_count=min_count)
    if fmt_norm == "auto":
        return read_jellyfish_table(path, min_count=min_count)
    raise ValueError(f"Unsupported k-mer table format: {fmt!r}")
