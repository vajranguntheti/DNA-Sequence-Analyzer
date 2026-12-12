# DNA Sequence Analyzer

A small, beginner-friendly Python command-line project for basic DNA sequence analysis.

## Features

- Validates DNA sequences containing `A`, `C`, `G`, `T`, and ambiguous `N`
- Calculates sequence length
- Calculates GC percentage (excluding `N` bases from the denominator)
- Generates the reverse complement
- Transcribes DNA to RNA (`T` → `U`)
- Translates complete codons in reading frame 1

## Requirements

- Python 3.9 or newer
- No third-party packages required

## Run it

Clone or download this repository, then open a terminal in the project folder.

Analyse a sequence directly:

```bash
python dna_tool.py --sequence ATGGCCATTGTAATGGGCCGCTGAAAGGGTGCCCGATAG
```

Analyse a FASTA file:

```bash
python dna_tool.py --fasta examples/sample.fasta
```

## Example input

The file `examples/sample.fasta` contains a short demonstration sequence.

## Important limitations

This is an educational starter project. Translation assumes the input is a coding sequence in the correct reading frame; it does not identify open reading frames or predict biological function. It is not intended for clinical diagnosis, variant interpretation, or patient-care decisions.

## Contributing

Suggestions, bug reports, and improvements are welcome. Please describe the change and include a small test example where possible.

## License

This project is released under the MIT License. See `LICENSE`.
