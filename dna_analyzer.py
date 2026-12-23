"""Small DNA sequence analysis tool for educational bioinformatics projects."""

import argparse
import json
from collections import Counter
from pathlib import Path

DNA_BASES = frozenset("ACGTN")
COMPLEMENT = str.maketrans("ACGTN", "TGCAN")


def normalize_dna(sequence: str) -> str:
    """Remove whitespace, uppercase, and validate DNA (A, C, G, T, N)."""
    clean = "".join(sequence.split()).upper()
    if not clean:
        raise ValueError("DNA sequence is empty.")
    invalid = sorted(set(clean) - DNA_BASES)
    if invalid:
        raise ValueError("Invalid DNA characters: " + ", ".join(invalid))
    return clean


def reverse_complement(sequence: str) -> str:
    """Return the DNA reverse complement, retaining ambiguous N bases."""
    return normalize_dna(sequence).translate(COMPLEMENT)[::-1]


def motif_positions(sequence: str, motif: str) -> list[int]:
    """Find exact motif matches, including overlaps, using 1-based coordinates."""
    sequence = normalize_dna(sequence)
    motif = normalize_dna(motif)
    return [
        i + 1
        for i in range(len(sequence) - len(motif) + 1)
        if sequence.startswith(motif, i)
    ]


def parse_fasta(text: str) -> list[tuple[str, str]]:
    """Read multi-record FASTA text, preserving each complete header."""
    records = []
    header = None
    chunks = []
    for line in text.splitlines():
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            if header is not None:
                records.append((header, normalize_dna("".join(chunks))))
            header = line[1:].strip()
            if not header:
                raise ValueError("FASTA header must not be empty.")
            chunks = []
        else:
            if header is None:
                raise ValueError("FASTA data must begin with a > header.")
            chunks.append(line)
    if header is None:
        raise ValueError("No FASTA records found.")
    records.append((header, normalize_dna("".join(chunks))))
    return records


def analyze(sequence: str, name: str = "sequence", motif: str | None = None) -> dict:
    """Calculate basic statistics for one DNA sequence."""
    sequence = normalize_dna(sequence)
    counts = Counter(sequence)
    base_counts = {base: counts[base] for base in "ACGTN"}
    known = sum(base_counts[base] for base in "ACGT")
    gc = (round(100 * (counts["G"] + counts["C"]) / known, 2)
          if known else None)
    result = {
        "name": name,
        "length_bp": len(sequence),
        "base_counts": base_counts,
        "gc_percent_known_bases": gc,
        "reverse_complement": reverse_complement(sequence),
        "rna_transcript": sequence.replace("T", "U"),
    }
    if motif is not None:
        motif = normalize_dna(motif)
        result["motif"] = motif
        result["motif_positions_1_based"] = motif_positions(sequence, motif)
    return result


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument("--sequence", help="Raw DNA sequence (A, C, G, T, N)")
    source.add_argument("--fasta", type=Path, help="Path to a DNA FASTA file")
    parser.add_argument("--motif", help="Optional literal DNA motif to find")
    parser.add_argument("--output", type=Path, help="Optional JSON output path")
    args = parser.parse_args()
    try:
        records = (parse_fasta(args.fasta.read_text(encoding="utf-8"))
                   if args.fasta else [("sequence", args.sequence)])
        results = [analyze(seq, name, args.motif) for name, seq in records]
        output = json.dumps(results, indent=2, allow_nan=False)
        if args.output:
            args.output.write_text(output + "\n", encoding="utf-8")
        else:
            print(output)
    except (OSError, ValueError) as error:
        parser.error(str(error))


if __name__ == "__main__":
    main()
