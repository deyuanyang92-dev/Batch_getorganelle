# Batch GetOrganelle

Batch-oriented utilities for organelle genome assembly workflows built around GetOrganelle.

## Contents

- `src/batch_getorganelle/`: packaged implementation for batch assembly, cleanup, summary, and Snakemake workflow support
- `src/genome_skimming_suite/`: alternate packaged namespace kept in the project
- `batch_getorganelle.py`: legacy entry script
- `docs/`: implementation notes
- top-level `*_batch.py` and related scripts: earlier workflow utilities kept for reference

## Install

```bash
pip install -e .
```

Optional extras:

```bash
pip install -e ".[gb]"
pip install -e ".[snake]"
pip install -e ".[all]"
```

## Usage

Using the packaged module:

```bash
PYTHONPATH=src python -m batch_getorganelle --help
```

Using the legacy script:

```bash
python batch_getorganelle.py --help
```

## Notes

- Generated benchmark outputs and local test datasets are intentionally excluded from version control.
- The project currently contains both `batch_getorganelle` and `genome_skimming_suite` package directories.
