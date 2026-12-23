"""Unit tests for the DNA analyzer; no external packages required."""

import unittest

from dna_analyzer import analyze, motif_positions, normalize_dna, parse_fasta, reverse_complement


class DNAAnalyzerTests(unittest.TestCase):
    def test_normalization(self):
        self.assertEqual(normalize_dna("ac gt\nN"), "ACGTN")

    def test_invalid_dna(self):
        for value in ("", "ACGU", "ACGX", "123"):
            with self.subTest(value=value), self.assertRaises(ValueError):
                normalize_dna(value)

    def test_base_counts_and_gc(self):
        result = analyze("ACGTNNGG")
        self.assertEqual(result["length_bp"], 8)
        self.assertEqual(result["base_counts"], {"A": 1, "C": 1, "G": 3, "T": 1, "N": 2})
        self.assertEqual(result["gc_percent_known_bases"], 66.67)

    def test_all_unknown_gc(self):
        self.assertIsNone(analyze("NNN")["gc_percent_known_bases"])

    def test_reverse_complement(self):
        self.assertEqual(reverse_complement("ATGCN"), "NGCAT")

    def test_transcription(self):
        self.assertEqual(analyze("ATGCN")["rna_transcript"], "AUGCN")

    def test_overlapping_motifs(self):
        self.assertEqual(motif_positions("ATATAT", "ATA"), [1, 3])
        self.assertEqual(motif_positions("ACGT", "GG"), [])

    def test_multirecord_fasta(self):
        self.assertEqual(parse_fasta(">sample1\nATGC\nAA\n>sample2\nNN\n"),
                         [("sample1", "ATGCAA"), ("sample2", "NN")])

    def test_malformed_fasta(self):
        for content in ("ATGC", ">", ">empty\n", ">x\nAU"):
            with self.subTest(content=content), self.assertRaises(ValueError):
                parse_fasta(content)


if __name__ == "__main__":
    unittest.main()
