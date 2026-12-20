"""Map reads onto graph nodes and count the hits."""

from __future__ import annotations

import gzip
import shutil
import subprocess
import sys
import tempfile
from collections.abc import Iterable, Iterator
from pathlib import Path

_COMPLEMENT = str.maketrans("ACGTN", "TGCAN")


def reverse_complement(sequence: str) -> str:
    """Reverse complement of an ACGTN sequence."""
    return sequence.upper().translate(_COMPLEMENT)[::-1]


def read_fastq(path: Path) -> Iterator[tuple[str, str]]:
    """Yield ``(read_id, sequence)`` from a FASTQ or FASTQ.GZ file.

    Sequence and quality may span more than one line. The record ends when
    the quality length matches the sequence length.
    """
    opener = gzip.open if path.suffix == ".gz" or path.name.endswith(".fastq.gz") else open
    with opener(path, "rt", encoding="utf-8") as handle:
        while True:
            header = handle.readline()
            if not header:
                return
            if not header.startswith("@"):
                raise ValueError(f"{path}: FASTQ record does not start with @")
            sequence_parts: list[str] = []
            while True:
                line = handle.readline()
                if not line:
                    raise ValueError(f"{path}: truncated FASTQ record")
                if line.startswith("+"):
                    break
                sequence_parts.append(line.strip())
            sequence = "".join(sequence_parts).upper()
            quality_parts: list[str] = []
            while sum(len(part) for part in quality_parts) < len(sequence):
                line = handle.readline()
                if not line:
                    raise ValueError(f"{path}: truncated FASTQ quality")
                quality_parts.append(line.strip())
            if sum(len(part) for part in quality_parts) != len(sequence):
                raise ValueError(f"{path}: FASTQ quality length does not match the sequence")
            read_id = header[1:].split()[0]
            yield read_id, sequence


def map_reads_exact(
    sequences: dict[str, str], reads: Iterable[tuple[str, str]]
) -> tuple[dict[str, float], float]:
    """Count reads whose sequence or reverse complement is a substring of a node.

    A read contained in several nodes adds an equal share to each of them.
    A read contained in none is unmapped.
    """
    node_reads = {node_id: 0.0 for node_id in sequences}
    unmapped = 0.0
    nodes = [(node_id, sequence.upper()) for node_id, sequence in sequences.items()]
    for _read_id, sequence in reads:
        query = sequence.upper()
        rc = reverse_complement(query)
        hits = [node_id for node_id, node_seq in nodes if query in node_seq or rc in node_seq]
        if not hits:
            unmapped += 1.0
            continue
        share = 1.0 / len(hits)
        for node_id in hits:
            node_reads[node_id] += share
    return node_reads, unmapped


def map_reads_minimap2(
    fasta: Path, reads: list[Path], *, minimap2: str = "minimap2"
) -> tuple[dict[str, float], float]:
    """Align reads to the assembly with minimap2 and count one hit per read.

    The node with the most matched bases keeps the read. A read with no PAF
    hit is unmapped. ``minimap2`` must be on PATH.
    """
    binary = shutil.which(minimap2)
    if binary is None:
        beside_python = Path(sys.executable).resolve().parent / minimap2
        if beside_python.is_file():
            binary = str(beside_python)
    if binary is None:
        raise FileNotFoundError("minimap2 is required to align reads to the graph")
    if not fasta.is_file() or fasta.stat().st_size == 0:
        raise FileNotFoundError(f"assembly FASTA is missing or empty: {fasta}")
    missing = [str(path) for path in reads if not path.is_file() or path.stat().st_size == 0]
    if not reads or missing:
        raise FileNotFoundError("read files are missing or empty: " + ", ".join(missing or ["(none)"]))
    # minimap2 keys hits by read name. Duplicate FASTQ names are rewritten so
    # each record is counted once.
    with tempfile.TemporaryDirectory(prefix="metamalevich-reads-") as tmp:
        renamed = Path(tmp) / "reads.fastq"
        total = 0
        with renamed.open("w", encoding="utf-8") as out:
            for path in reads:
                n_here = 0
                for _read_id, sequence in read_fastq(path):
                    total += 1
                    n_here += 1
                    out.write(f"@r{total}\n{sequence}\n+\n{'I' * len(sequence)}\n")
                if n_here == 0:
                    raise ValueError(f"{path}: FASTQ contains no reads")
        command = [binary, "-x", "map-ont", "-t", "2", str(fasta), str(renamed)]
        completed = subprocess.run(command, check=False, capture_output=True, text=True)
    if completed.returncode != 0:
        raise RuntimeError(f"minimap2 failed: {completed.stderr.strip() or completed.returncode}")
    best: dict[str, tuple[int, str]] = {}
    for line in completed.stdout.splitlines():
        if not line or line.startswith("#"):
            continue
        fields = line.split("\t")
        if len(fields) < 12:
            raise ValueError(f"short PAF line: {line}")
        query, target, matches = fields[0], fields[5], int(fields[9])
        previous = best.get(query)
        if previous is None or matches > previous[0]:
            best[query] = (matches, target)
    node_reads: dict[str, float] = {}
    for _matches, target in best.values():
        node_reads[target] = node_reads.get(target, 0.0) + 1.0
    unmapped = float(total - len(best))
    if unmapped < 0:
        raise ValueError("minimap2 reported more aligned reads than the FASTQ files contain")
    return node_reads, unmapped
