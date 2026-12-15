"""Unit tests for FASTA parsing, normalization, validation, and analysis."""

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


if __name__ == "__main__":
    unittest.main()
