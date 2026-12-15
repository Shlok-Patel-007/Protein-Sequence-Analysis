"""Protein Sequence Analysis Using Python.

Parses protein sequences from a FASTA file, validates and normalizes amino acid
residues, distinguishes standard amino acids from ambiguous IUPAC symbols,
analyses sequence length variation and residue frequencies, prints numerical
summaries, and saves an alphabetically ordered bar chart to
results/amino_acid_distribution.png.
"""

import argparse
from collections import Counter
import csv
from dataclasses import dataclass
import os
from typing import Dict, List, Optional, Sequence, Tuple

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

# 20 standard proteinogenic amino acids (IUPAC single-letter codes)
STANDARD_AMINO_ACIDS = frozenset("ACDEFGHIKLMNPQRSTVWY")

# Ambiguous IUPAC amino acid codes:
# B = Asp or Asn (Asx), Z = Glu or Gln (Glx), J = Leu or Ile (Xle), X = any/unknown
AMBIGUOUS_AMINO_ACIDS = frozenset("BXZJ")

VALID_AMINO_ACIDS = STANDARD_AMINO_ACIDS | AMBIGUOUS_AMINO_ACIDS


@dataclass(frozen=True)
class AnalysisResult:
    """Structured output from analysing a collection of protein sequences."""

    lengths: Dict[str, int]
    standard_counts: Counter
    ambiguous_counts: Counter
    top_residues: List[Tuple[str, int]]

    @property
    def total_residues(self) -> int:
        return sum(self.lengths.values())

    @property
    def total_standard(self) -> int:
        return sum(self.standard_counts.values())

    @property
    def total_ambiguous(self) -> int:
        return sum(self.ambiguous_counts.values())

    @property
    def length_stats(self) -> Tuple[int, int, float]:
        """Return (min_length, max_length, mean_length) across analysed proteins."""
        values = list(self.lengths.values())
        return min(values), max(values), sum(values) / len(values)


def normalize_sequence(raw_sequence: str) -> str:
    """Remove all whitespace and convert an amino acid sequence to uppercase."""
    return "".join(raw_sequence.split()).upper()


def validate_sequence(protein_id: str, sequence: str) -> None:
    """Ensure a sequence is non-empty and contains only valid residue codes."""
    if not sequence:
        raise ValueError(f"Protein sequence '{protein_id}' is empty.")

    invalid_chars = sorted(set(sequence) - VALID_AMINO_ACIDS)
    if invalid_chars:
        raise ValueError(
            f"Invalid amino acid character(s) in '{protein_id}': "
            f"{', '.join(invalid_chars)}"
        )


def read_fasta(file_path: str) -> Dict[str, str]:
    """Parse, normalize, and validate protein sequences from a FASTA file.

    Combines multi-line sequence records into a single continuous uppercase
    string without whitespace, and rejects empty files, empty headers, empty
    sequences, or invalid amino acid characters.
    """
    if not os.path.isfile(file_path):
        raise FileNotFoundError(f"FASTA file not found: {file_path}")

    sequences: Dict[str, str] = {}
    current_id: Optional[str] = None
    seq_chunks: List[str] = []

    with open(file_path, "r", encoding="utf-8") as fasta_file:
        for line_num, raw_line in enumerate(fasta_file, start=1):
            stripped = raw_line.strip()
            if not stripped:
                continue

            if stripped.startswith(">"):
                if current_id is not None:
                    full_seq = normalize_sequence("".join(seq_chunks))
                    validate_sequence(current_id, full_seq)
                    sequences[current_id] = full_seq

                header_text = stripped[1:].strip()
                if not header_text:
                    raise ValueError(
                        f"Empty FASTA header on line {line_num} in: {file_path}"
                    )

                # Extract the primary identifier (first whitespace-delimited token)
                current_id = header_text.split()[0]
                if current_id in sequences:
                    raise ValueError(
                        f"Duplicate protein identifier '{current_id}' on line {line_num}."
                    )
                seq_chunks = []
            else:
                if current_id is None:
                    raise ValueError(
                        f"Invalid FASTA format on line {line_num}: "
                        "sequence data found before header."
                    )
                seq_chunks.append(stripped)

    if current_id is not None:
        full_seq = normalize_sequence("".join(seq_chunks))
        validate_sequence(current_id, full_seq)
        sequences[current_id] = full_seq

    if not sequences:
        raise ValueError(f"FASTA file contains no sequences: {file_path}")

    return sequences


def analyze_sequences(
    sequences: Dict[str, str],
    top_n: int = 5,
) -> AnalysisResult:
    """Compute per-protein lengths, standard/ambiguous counts, and top residues."""
    if not sequences:
        raise ValueError("Cannot analyse an empty sequence collection.")
    if top_n < 1:
        raise ValueError("top_n must be at least 1.")

    lengths: Dict[str, int] = {}
    standard_counts: Counter = Counter()
    ambiguous_counts: Counter = Counter()

    for protein_id, raw_sequence in sequences.items():
        if not protein_id or not protein_id.strip():
            raise ValueError("Protein identifier must be a non-empty string.")

        sequence = normalize_sequence(raw_sequence)
        validate_sequence(protein_id, sequence)

        lengths[protein_id] = len(sequence)
        for residue in sequence:
            if residue in STANDARD_AMINO_ACIDS:
                standard_counts[residue] += 1
            else:
                ambiguous_counts[residue] += 1

    # Deterministic tie-breaking: highest frequency first, then alphabetical
    top_residues = sorted(
        standard_counts.items(),
        key=lambda item: (-item[1], item[0]),
    )[:top_n]

    return AnalysisResult(
        lengths=lengths,
        standard_counts=standard_counts,
        ambiguous_counts=ambiguous_counts,
        top_residues=top_residues,
    )


def plot_amino_acid_distribution(
    standard_counts: Counter,
    ambiguous_counts: Optional[Counter],
    output_path: str,
) -> None:
    """Generate and save an alphabetically sorted bar chart of residue counts."""
    output_dir = os.path.dirname(output_path)
    if output_dir:
        os.makedirs(output_dir, exist_ok=True)

    standard_labels = sorted(STANDARD_AMINO_ACIDS)
    standard_values = [standard_counts.get(aa, 0) for aa in standard_labels]

    ambiguous_labels = sorted(ambiguous_counts.keys()) if ambiguous_counts else []
    ambiguous_values = (
        [ambiguous_counts[sym] for sym in ambiguous_labels]
        if ambiguous_counts
        else []
    )

    all_labels = standard_labels + ambiguous_labels
    all_values = standard_values + ambiguous_values
    colors = ["#2b6cb0"] * len(standard_labels) + ["#dd6b20"] * len(ambiguous_labels)
    edge_colors = ["#1a365d"] * len(standard_labels) + ["#7b341e"] * len(ambiguous_labels)

    fig, ax = plt.subplots(figsize=(12, 6))
    bars = ax.bar(
        all_labels,
        all_values,
        color=colors,
        edgecolor=edge_colors,
        linewidth=0.8,
    )

    if ambiguous_labels:
        from matplotlib.patches import Patch

        ax.legend(
            handles=[
                Patch(facecolor="#2b6cb0", edgecolor="#1a365d", label="Standard Amino Acids"),
                Patch(facecolor="#dd6b20", edgecolor="#7b341e", label="Ambiguous Symbols (B, X, Z, J)"),
            ],
            loc="upper right",
        )

    ax.set_title(
        "Amino Acid Frequency Distribution Across Analysed Protein Sequences",
        fontsize=14,
        fontweight="bold",
        pad=14,
    )
    ax.set_xlabel("Amino Acid (Alphabetical Single-Letter Code)", fontsize=11, labelpad=8)
    ax.set_ylabel("Frequency (Residue Count)", fontsize=11, labelpad=8)
    ax.grid(axis="y", linestyle="--", alpha=0.4)
    ax.set_axisbelow(True)

    max_count = max(all_values) if all_values else 0
    ax.set_ylim(0, max_count * 1.15 if max_count else 1)

    for bar in bars:
        height = bar.get_height()
        ax.annotate(
            f"{int(height)}",
            xy=(bar.get_x() + bar.get_width() / 2, height),
            xytext=(0, 3),
            textcoords="offset points",
            ha="center",
            va="bottom",
            fontsize=9,
        )

    fig.tight_layout()
    fig.savefig(output_path, dpi=300)
    plt.close(fig)


def export_frequency_csv(result: AnalysisResult, csv_path: str) -> None:
    """Export standard and ambiguous amino acid counts to a CSV file."""
    output_dir = os.path.dirname(csv_path)
    if output_dir:
        os.makedirs(output_dir, exist_ok=True)

    total_residues = result.total_residues
    with open(csv_path, "w", newline="", encoding="utf-8") as csv_file:
        writer = csv.writer(csv_file)
        writer.writerow(["amino_acid", "category", "count", "percentage_of_total"])

        for aa in sorted(STANDARD_AMINO_ACIDS):
            count = result.standard_counts.get(aa, 0)
            pct = (count / total_residues * 100) if total_residues else 0.0
            writer.writerow([aa, "standard", count, f"{pct:.2f}"])

        for sym in sorted(result.ambiguous_counts):
            count = result.ambiguous_counts[sym]
            pct = (count / total_residues * 100) if total_residues else 0.0
            writer.writerow([sym, "ambiguous", count, f"{pct:.2f}"])


def print_summary(
    result: AnalysisResult,
    output_path: str,
    csv_path: Optional[str] = None,
) -> None:
    """Display numerical analysis results in the console."""
    print("=" * 64)
    print("Protein Sequence Analysis Summary")
    print("=" * 64)

    print("\n1. Protein Sequence Lengths:")
    for protein_id, length in result.lengths.items():
        share = (length / result.total_residues * 100) if result.total_residues else 0.0
        print(f"   - {protein_id}: {length} amino acids ({share:.2f}%)")
    min_len, max_len, mean_len = result.length_stats
    print(f"   Total sequences analysed: {len(result.lengths)}")
    print(f"   Length range: min={min_len}, max={max_len}, mean={mean_len:.2f}")
    print(
        f"   Total residues: {result.total_residues} "
        f"(standard: {result.total_standard}, ambiguous: {result.total_ambiguous})"
    )

    print(f"\n2. Top {len(result.top_residues)} Most Frequent Standard Amino Acids:")
    for rank, (aa, count) in enumerate(result.top_residues, start=1):
        percentage = (count / result.total_standard * 100) if result.total_standard else 0.0
        print(f"   {rank}. {aa}: {count} ({percentage:.2f}% of standard residues)")

    print("\n3. Standard Amino Acid Frequency Counts (Alphabetical):")
    for aa in sorted(STANDARD_AMINO_ACIDS):
        print(f"   {aa}: {result.standard_counts.get(aa, 0)}")

    print("\n4. Ambiguous Residue Symbols (B, X, Z, J):")
    if result.ambiguous_counts:
        for sym in sorted(result.ambiguous_counts):
            print(f"   {sym}: {result.ambiguous_counts[sym]}")
    else:
        print("   None detected.")

    print(f"\n5. Visualization saved to: {output_path}")
    if csv_path:
        print(f"6. CSV summary saved to: {csv_path}")
    print("=" * 64)


def parse_args(argv: Optional[Sequence[str]] = None) -> argparse.Namespace:
    """Parse command-line options for the protein sequence analysis pipeline."""
    base_dir = os.path.dirname(os.path.abspath(__file__))
    parser = argparse.ArgumentParser(
        description="Analyse protein sequence lengths and amino acid composition from a FASTA file."
    )
    parser.add_argument(
        "-i",
        "--input",
        default=os.path.join(base_dir, "sequences.fasta"),
        help="Path to the input FASTA file (default: sequences.fasta).",
    )
    parser.add_argument(
        "-o",
        "--output",
        default=os.path.join(base_dir, "results", "amino_acid_distribution.png"),
        help="Path to save the amino acid distribution bar chart.",
    )
    parser.add_argument(
        "-c",
        "--csv",
        default=os.path.join(base_dir, "results", "amino_acid_summary.csv"),
        help="Path to save the amino acid frequency CSV summary.",
    )
    parser.add_argument(
        "-n",
        "--top-n",
        type=int,
        default=5,
        help="Number of most frequent standard amino acids to report (default: 5).",
    )
    return parser.parse_args(argv)


def main(argv: Optional[Sequence[str]] = None) -> None:
    """Run the FASTA protein sequence analysis pipeline."""
    args = parse_args(argv)

    sequences = read_fasta(args.input)
    result = analyze_sequences(sequences, top_n=args.top_n)
    plot_amino_acid_distribution(
        result.standard_counts,
        result.ambiguous_counts,
        args.output,
    )
    export_frequency_csv(result, args.csv)
    print_summary(result, args.output, args.csv)


if __name__ == "__main__":
    main()
