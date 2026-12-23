# DNA Sequence Analyzer

An educational Python bioinformatics project exploring basic DNA sequence analysis. This is an AI-assisted starter project for my learning portfolio as a Bioengineering student, which I will extend as I build my practical skills.

## What it does

- Validates DNA sequences consisting of A, C, G, T and N.
- Reads raw DNA or multi-record FASTA files.
- Reports sequence length, individual base counts and GC percentage.
- Calculates reverse complements and coding-strand RNA transcripts.
- Finds exact motifs, including overlapping matches, with 1-based coordinates.
- Prints structured JSON or writes a report to a file.

GC percentage uses only known A/C/G/T bases in the denominator. An all-N sequence has undefined GC content (JSON null). N represents an unknown nucleotide; motif matching is literal, not wildcard-based.

## Run locally

Requires Python 3.10 or later. No third-party packages needed.

```bash
git clone https://github.com/adityabenare07/dna-sequence-analyzer.git
cd dna-sequence-analyzer
python dna_analyzer.py --sequence ATGCGTACGT --motif ACG
python dna_analyzer.py --fasta sample.fasta --motif ATA --output report.json
python -m unittest discover -v
```

For the first example, the sequence has 10 bases, 50% GC content, and an ACG motif starting at position 7. The reverse complement is ACGTACGCAT.

## Repository structure

| File | Purpose |
|---|---|
| `dna_analyzer.py` | Sequence analysis functions and command-line interface |
| `sample.fasta` | Two short synthetic sequences for learning |
| `test_dna_analyzer.py` | Unit tests for validation, GC content, FASTA parsing and motif matching |
| `README.md` | Project overview and instructions |

## My learning goals

- [ ] Explain each function and calculate GC content by hand.
- [ ] Run the tests locally and add my own edge cases.
- [ ] Build a CSV reporting option for multiple records.
- [ ] Learn Biopython and compare its FASTA parser against this implementation.
- [ ] Document findings using a suitable public reference sequence.

This starter uses synthetic DNA only. It is for educational exploration, not clinical interpretation or diagnosis.
