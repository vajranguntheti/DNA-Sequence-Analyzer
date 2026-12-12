#!/usr/bin/env python3
"""
A beginner-friendly DNA sequence analysis tool.

Features:
- Validate DNA sequences (A, C, G, T, and N)
- Calculate sequence length and GC content
- Generate the reverse complement
- Transcribe DNA to RNA
- Translate a coding sequence in the first reading frame
- Read sequences from FASTA files
"""

import argparse
from pathlib import Path

CODON_TABLE = {
    "TTT":"F","TTC":"F","TTA":"L","TTG":"L",
    "TCT":"S","TCC":"S","TCA":"S","TCG":"S",
    "TAT":"Y","TAC":"Y","TAA":"*","TAG":"*",
    "TGT":"C","TGC":"C","TGA":"*","TGG":"W",
    "CTT":"L","CTC":"L","CTA":"L","CTG":"L",
    "CCT":"P","CCC":"P","CCA":"P","CCG":"P",
    "CAT":"H","CAC":"H","CAA":"Q","CAG":"Q",
    "CGT":"R","CGC":"R","CGA":"R","CGG":"R",
    "ATT":"I","ATC":"I","ATA":"I","ATG":"M",
    "ACT":"T","ACC":"T","ACA":"T","ACG":"T",
    "AAT":"N","AAC":"N","AAA":"K","AAG":"K",
    "AGT":"S","AGC":"S","AGA":"R","AGG":"R",
    "GTT":"V","GTC":"V","GTA":"V","GTG":"V",
    "GCT":"A","GCC":"A","GCA":"A","GCG":"A",
    "GAT":"D","GAC":"D","GAA":"E","GAG":"E",
    "GGT":"G","GGC":"G","GGA":"G","GGG":"G",
}

VALID_BASES = set("ACGTN")


def clean_sequence(sequence: str) -> str:
    """Remove whitespace and convert a sequence to uppercase."""
    return "".join(sequence.split()).upper()


def validate_sequence(sequence: str) -> None:
    """Raise ValueError if unsupported symbols occur."""
    invalid = sorted(set(sequence) - VALID_BASES)
    if invalid:
        raise ValueError(
            "Unsupported character(s): " + ", ".join(invalid)
            + ". Use only A, C, G, T, or N."
        )


def gc_content(sequence: str) -> float:
    """Return GC percentage, excluding ambiguous N bases from the denominator."""
    informative_bases = [base for base in sequence if base in "ACGT"]
    if not informative_bases:
        return 0.0
    gc_count = sum(base in "GC" for base in informative_bases)
    return 100.0 * gc_count / len(informative_bases)


def reverse_complement(sequence: str) -> str:
    """Return the reverse complement of a DNA sequence."""
    complement = str.maketrans("ACGTN", "TGCAN")
    return sequence.translate(complement)[::-1]


def transcribe(sequence: str) -> str:
    """Transcribe coding DNA to RNA by replacing T with U."""
    return sequence.replace("T", "U")


def translate(sequence: str) -> str:
    """Translate complete codons in reading frame 1; incomplete tail is ignored."""
    protein = []
    for index in range(0, len(sequence) - 2, 3):
        codon = sequence[index:index + 3]
        if "N" in codon:
            protein.append("X")
        else:
            protein.append(CODON_TABLE[codon])
    return "".join(protein)


def read_fasta(path: Path) -> tuple[str, str]:
    """Read the first sequence from a FASTA file."""
    header = path.name
    sequence_parts = []
    with path.open("r", encoding="utf-8") as handle:
        for line in handle:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if sequence_parts:
                    break
                header = line[1:].strip() or header
            else:
                sequence_parts.append(line)
    if not sequence_parts:
        raise ValueError("No sequence found in the FASTA file.")
    return header, clean_sequence("".join(sequence_parts))


def analyse(sequence: str, label: str = "Input sequence") -> str:
    sequence = clean_sequence(sequence)
    validate_sequence(sequence)
    return "\n".join([
        f"Sequence: {label}",
        f"Length: {len(sequence)} bp",
        f"GC content: {gc_content(sequence):.2f}%",
        f"Reverse complement: {reverse_complement(sequence)}",
        f"RNA transcript: {transcribe(sequence)}",
        f"Protein (frame 1): {translate(sequence)}",
        "",
        "Note: Translation assumes the supplied sequence is a coding sequence",
        "in the correct reading frame. This is an educational utility, not a",
        "clinical variant interpretation tool."
    ])


def main():
    parser = argparse.ArgumentParser(
        description="Calculate basic properties of a DNA sequence."
    )
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument("--sequence", help="DNA sequence, e.g. ATGCGTAA")
    source.add_argument("--fasta", type=Path, help="Path to a FASTA file")
    args = parser.parse_args()

    try:
        if args.fasta:
            label, sequence = read_fasta(args.fasta)
        else:
            label, sequence = "Command-line sequence", clean_sequence(args.sequence)
        print(analyse(sequence, label))
    except (OSError, ValueError) as error:
        parser.error(str(error))


if __name__ == "__main__":
    main()
