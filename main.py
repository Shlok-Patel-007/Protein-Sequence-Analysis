"""Protein Sequence Analysis Using Python.

Parses protein sequences from a FASTA file, analyses sequence length variation
and amino acid frequencies, prints numerical summaries, and saves a bar chart
of the amino acid distribution to results/amino_acid_distribution.png.
"""

from collections import Counter
import os
from typing import Dict, List, Tuple

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


def read_fasta(file_path: str) -> Dict[str, str]:
    """Parse a FASTA file and return a mapping of sequence IDs to sequences.

    Combines multi-line sequence records into a single continuous uppercase
    string for each protein identifier.
    """
    if not os.path.isfile(file_path):
        raise FileNotFoundError(f"FASTA file not found: {file_path}")

    sequences: Dict[str, str] = {}
    current_id: str | None = None
    seq_chunks: List[str] = []

    with open(file_path, "r", encoding="utf-8") as fasta_file:
        for raw_line in fasta_file:
            line = raw_line.strip()
            if not line:
                continue

            if line.startswith(">"):
                if current_id is not None:
                    sequences[current_id] = "".join(seq_chunks)
                # Extract the primary identifier (first whitespace-delimited token)
                current_id = line[1:].strip().split()[0]
                seq_chunks = []
            else:
                if current_id is None:
                    raise ValueError(
                        "Invalid FASTA format: sequence data found before header."
                    )
                seq_chunks.append(line.upper())

    if current_id is not None:
        sequences[current_id] = "".join(seq_chunks)

    if not sequences:
        raise ValueError(f"No valid FASTA sequences found in: {file_path}")

    return sequences


def analyze_sequences(
    sequences: Dict[str, str],
) -> Tuple[Dict[str, int], Counter, List[Tuple[str, int]]]:
    """Compute per-protein lengths, overall amino acid counts, and top 5 residues."""
    lengths: Dict[str, int] = {}
    total_counts: Counter = Counter()

    for protein_id, sequence in sequences.items():
        lengths[protein_id] = len(sequence)
        total_counts.update(sequence)

    top_five = total_counts.most_common(5)
    return lengths, total_counts, top_five


def plot_amino_acid_distribution(
    frequencies: Counter,
    output_path: str,
) -> None:
    """Generate and save a bar chart of amino acid frequencies."""
    output_dir = os.path.dirname(output_path)
    if output_dir:
        os.makedirs(output_dir, exist_ok=True)

    sorted_items = sorted(frequencies.items(), key=lambda item: (-item[1], item[0]))
    amino_acids = [item[0] for item in sorted_items]
    counts = [item[1] for item in sorted_items]

    fig, ax = plt.subplots(figsize=(11, 6))
    bars = ax.bar(amino_acids, counts, color="#2b6cb0", edgecolor="#1a365d", linewidth=0.8)

    ax.set_title(
        "Amino Acid Frequency Distribution Across Analysed Protein Sequences",
        fontsize=14,
        fontweight="bold",
        pad=14,
    )
    ax.set_xlabel("Amino Acid (Single-Letter Code)", fontsize=11, labelpad=8)
    ax.set_ylabel("Frequency (Residue Count)", fontsize=11, labelpad=8)
    ax.grid(axis="y", linestyle="--", alpha=0.4)
    ax.set_axisbelow(True)

    max_count = max(counts) if counts else 0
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


def print_summary(
    lengths: Dict[str, int],
    frequencies: Counter,
    top_five: List[Tuple[str, int]],
    output_path: str,
) -> None:
    """Display numerical analysis results in the console."""
    total_residues = sum(lengths.values())

    print("=" * 60)
    print("Protein Sequence Analysis Summary")
    print("=" * 60)

    print("\n1. Protein Sequence Lengths:")
    for protein_id, length in lengths.items():
        print(f"   - {protein_id}: {length} amino acids")
    print(f"   Total sequences analysed: {len(lengths)}")
    print(f"   Total amino acid residues: {total_residues}")

    print("\n2. Five Most Frequently Occurring Amino Acids:")
    for rank, (aa, count) in enumerate(top_five, start=1):
        percentage = (count / total_residues * 100) if total_residues else 0.0
        print(f"   {rank}. {aa}: {count} ({percentage:.2f}%)")

    print("\n3. Overall Amino Acid Frequency Counts:")
    for aa, count in sorted(frequencies.items(), key=lambda item: (-item[1], item[0])):
        print(f"   {aa}: {count}")

    print(f"\n4. Visualization saved to: {output_path}")
    print("=" * 60)


def main() -> None:
    """Run the FASTA protein sequence analysis pipeline."""
    base_dir = os.path.dirname(os.path.abspath(__file__))
    fasta_path = os.path.join(base_dir, "sequences.fasta")
    output_path = os.path.join(base_dir, "results", "amino_acid_distribution.png")

    sequences = read_fasta(fasta_path)
    lengths, frequencies, top_five = analyze_sequences(sequences)
    plot_amino_acid_distribution(frequencies, output_path)
    print_summary(lengths, frequencies, top_five, output_path)


if __name__ == "__main__":
    main()
