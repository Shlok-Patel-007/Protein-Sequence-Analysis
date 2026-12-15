# Protein Sequence Analysis Using Python

## 1. Project Overview

This project implements a Python-based bioinformatics pipeline for analysing protein sequences stored in FASTA format. It examines sequence length variation and amino acid composition to identify basic patterns in protein structure at the primary sequence level.

Using Python's built-in data structures and Matplotlib, the pipeline parses FASTA files, calculates protein lengths, determines amino acid frequencies, and generates visual representations of amino acid distributions.

## 2. Dataset

The project uses a sample FASTA dataset (`sequences.fasta`) containing three protein sequences:

| Protein | Description |
| :--- | :--- |
| **Hemoglobin Subunit Alpha** | Alpha subunit of haemoglobin, involved in oxygen transport. |
| **Cytochrome C** | A haem-containing protein involved in electron transport. |
| **Keratin Fragment** | A fragment of a structural protein associated with cellular and tissue integrity. |

> **Note:** The supplied sequences are a small illustrative dataset and should not be treated as a representative sample of the proteome. Larger sequence collections can be obtained from [UniProt](https://www.uniprot.org/).

## 3. Methodology

1. **FASTA File Parsing & Validation (`read_fasta`)**: Reads `sequences.fasta`, extracts protein identifiers, normalizes sequences (uppercase, whitespace removed), rejects empty FASTA files/headers/sequences and invalid amino acid characters, and joins multi-line records into continuous strings.
2. **Protein Length Analysis (`analyze_sequences`)**: Computes the residue count $L_i$ for each protein sequence.
3. **Amino Acid Frequency Analysis**: Uses `collections.Counter` to compute frequencies $F(a)$ across all proteins while distinguishing the 20 standard amino acids (`A`–`Y`) from ambiguous IUPAC symbols (`B`, `X`, `Z`, `J`), and identifies the five most common standard amino acids.
4. **Data Visualization (`plot_amino_acid_distribution`)**: Generates an alphabetically ordered bar chart of amino acid frequencies using Matplotlib for reproducible cross-dataset comparison and saves it to `results/amino_acid_distribution.png`.

## 4. Project Structure

```text
protein-sequence-analysis/
├── sequences.fasta
├── main.py
├── results/
│   ├── amino_acid_distribution.png
│   └── amino_acid_summary.csv
├── tests/
│   └── test_main.py
├── .gitignore
├── README.md
└── requirements.txt
```

## 5. Running the Project

### Prerequisites

- Python 3.x
- Matplotlib

### Installation

```bash
pip install -r requirements.txt
```

### Execution

Run with the default dataset (`sequences.fasta`):

```bash
python main.py
```

Or pass custom CLI options:

```bash
python main.py --input path/to/proteins.fasta --output results/chart.png --csv results/summary.csv --top-n 5
```

### Running Tests

```bash
python -m unittest discover -s tests -v
```

## 6. Expected Outputs

- **Console output**: Per-protein sequence lengths and percentage shares, length range (`min`, `max`, `mean`), top-N most frequent standard amino acids, full alphabetical standard residue counts, and any detected ambiguous IUPAC symbols (`B`, `X`, `Z`, `J`).
- **Visualization**: Alphabetically ordered bar chart saved at `results/amino_acid_distribution.png`.
- **CSV Summary**: Tabular counts and percentages saved at `results/amino_acid_summary.csv`.
