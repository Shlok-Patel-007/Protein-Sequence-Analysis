"""Unit tests for FASTA parsing, normalization, validation, and analysis."""

import csv
import os
import tempfile
import unittest

import main as psa


class TestFastaParsingAndValidation(unittest.TestCase):
    """Verify read_fasta, normalize_sequence, and validate_sequence."""

    def _write_temp_fasta(self, content: str) -> str:
        fd, path = tempfile.mkstemp(suffix=".fasta", text=True)
        with os.fdopen(fd, "w", encoding="utf-8") as handle:
            handle.write(content)
        self.addCleanup(lambda: os.path.exists(path) and os.remove(path))
        return path

    def test_empty_and_whitespace_only_files_raise(self) -> None:
        empty_path = self._write_temp_fasta("")
        blank_path = self._write_temp_fasta("   \n\t\n  ")
        with self.assertRaises(ValueError):
            psa.read_fasta(empty_path)
        with self.assertRaises(ValueError):
            psa.read_fasta(blank_path)

    def test_missing_file_raises(self) -> None:
        with self.assertRaises(FileNotFoundError):
            psa.read_fasta("does_not_exist_12345.fasta")

    def test_empty_header_and_empty_sequence_raise(self) -> None:
        empty_header = self._write_temp_fasta(">   \nACDE\n")
        empty_seq = self._write_temp_fasta(">ProtA\n>ProtB\nACDE\n")
        with self.assertRaises(ValueError):
            psa.read_fasta(empty_header)
        with self.assertRaises(ValueError):
            psa.read_fasta(empty_seq)

    def test_sequence_before_header_and_duplicate_ids_raise(self) -> None:
        no_header = self._write_temp_fasta("ACDEFG\n")
        dup_id = self._write_temp_fasta(">ProtA\nACDE\n>ProtA\nFGHI\n")
        with self.assertRaises(ValueError):
            psa.read_fasta(no_header)
        with self.assertRaises(ValueError):
            psa.read_fasta(dup_id)

    def test_invalid_amino_acid_characters_raise(self) -> None:
        bad_path = self._write_temp_fasta(">ProtBad\nACDE123?\n")
        with self.assertRaises(ValueError) as ctx:
            psa.read_fasta(bad_path)
        self.assertIn("ProtBad", str(ctx.exception))

    def test_multiline_normalization_and_whitespace_stripping(self) -> None:
        fasta_path = self._write_temp_fasta(
            ">Prot_One optional description\n"
            "  a c d \t e \n"
            " f g h i \n"
        )
        sequences = psa.read_fasta(fasta_path)
        self.assertEqual(sequences, {"Prot_One": "ACDEFGHI"})


class TestAnalysisAndOutputs(unittest.TestCase):
    """Verify sequence analysis, CSV export, plotting, and CLI execution."""

    def test_distinguishes_standard_and_ambiguous_residues(self) -> None:
        result = psa.analyze_sequences({"P1": "AACDXBZJ", "P2": "AA"})
        self.assertEqual(result.lengths, {"P1": 8, "P2": 2})
        self.assertEqual(result.total_residues, 10)
        self.assertEqual(result.total_standard, 6)
        self.assertEqual(result.total_ambiguous, 4)
        self.assertEqual(dict(result.ambiguous_counts), {"X": 1, "B": 1, "Z": 1, "J": 1})
        self.assertEqual(result.length_stats, (2, 8, 5.0))

    def test_deterministic_tie_breaking_in_top_residues(self) -> None:
        result = psa.analyze_sequences({"P1": "KGAAGK"}, top_n=2)
        # Counts: A=2, G=2, K=2 -> alphabetical tie-break returns A then G
        self.assertEqual(result.top_residues, [("A", 2), ("G", 2)])

    def test_export_csv_and_plot_creation(self) -> None:
        result = psa.analyze_sequences({"P1": "ACDEFGXBZ"})
        with tempfile.TemporaryDirectory() as tmpdir:
            csv_path = os.path.join(tmpdir, "summary.csv")
            png_path = os.path.join(tmpdir, "chart.png")

            psa.export_frequency_csv(result, csv_path)
            psa.plot_amino_acid_distribution(
                result.standard_counts, result.ambiguous_counts, png_path
            )

            self.assertTrue(os.path.isfile(csv_path))
            self.assertGreater(os.path.getsize(png_path), 0)

            with open(csv_path, "r", encoding="utf-8", newline="") as handle:
                rows = list(csv.DictReader(handle))

            self.assertEqual(len(rows), 23)  # 20 standard + 3 ambiguous (B, X, Z)
            by_code = {row["amino_acid"]: row for row in rows}
            self.assertEqual(by_code["A"]["category"], "standard")
            self.assertEqual(by_code["A"]["count"], "1")
            self.assertEqual(by_code["X"]["category"], "ambiguous")

    def test_cli_main_pipeline_with_custom_paths(self) -> None:
        with tempfile.TemporaryDirectory() as tmpdir:
            fasta_path = os.path.join(tmpdir, "sample.fasta")
            png_path = os.path.join(tmpdir, "out", "dist.png")
            csv_path = os.path.join(tmpdir, "out", "dist.csv")
            with open(fasta_path, "w", encoding="utf-8") as handle:
                handle.write(">Seq1\nMVLSPADKTN\n>Seq2\nMGDVEK\n")

            psa.main(
                [
                    "--input",
                    fasta_path,
                    "--output",
                    png_path,
                    "--csv",
                    csv_path,
                    "--top-n",
                    "3",
                ]
            )

            self.assertTrue(os.path.isfile(png_path))
            self.assertTrue(os.path.isfile(csv_path))


if __name__ == "__main__":
    unittest.main()
