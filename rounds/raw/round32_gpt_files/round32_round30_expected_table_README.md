# Round 32 expected tables for the 62 synthetic Round-30 reads

This expected table was produced from the written rules in `analysis/results/PREREG.md` v0.15, not by importing or calling the project code.

## Files

- `round32_round30_expected_table_7sets.tsv`: all seven positional matrix sets; 1,205 non-zero rows plus the header.
- `round32_round30_expected_table_3newsets.tsv`: only the three newly requested sets; 451 non-zero rows plus the header.
- `round32_round30_expected_table_generator.py`: self-contained, standard-library-only generator.

The three new set memberships are:
- `S0-anchor`: valid, unique exact primer sites, Hamming distance minus optimal global unit-cost edit distance = 0.
- `S0-save1`: same eligibility, saving = 0 or 1.
- `S1-anchor`: the PREREG one-mismatch primer-candidate conditions and saving = 0.

All three use the position-by-position span for their matrix, as specified in PREREG. The strict sets still require the sole optimal alignment to be the diagonal one.

## Reproduction

```bash
python3 round32_round30_expected_table_generator.py round30_track_b03_synthetic_reads.tsv round32_round30_expected_table_7sets.tsv
python3 round32_round30_expected_table_generator.py round30_track_b03_synthetic_reads.tsv round32_round30_expected_table_3newsets.tsv --only-new
```

## Membership counts

| set | minus | plus |
|---|---:|---:|
| S0-anchor | 20 | 20 |
| S0-save1 | 21 | 21 |
| S1-anchor | 23 | 23 |

The original four sets (`S0-direct`, `S0-direct-norepeat`, `S0-model`, `S1`) reproduce the previously sent 754-row expected table exactly by `(set, strand, table, key, value)`: 754/754 values match.

## SHA-256

- Full seven-set table: `7862419f2c9312288deeea17fbfffde67b1d37f81076bc0d58bc1ec94fca9149`
- Three-new-set table: `1781283d4aec49e745f25149e77735e162ded64b66a1aebee7da7cd138799aa3`
- Generator: `8fc5c6d030216adf2aec8b5bb222b7cbca92952fee72fd285500b7bbd7b12e9a`
- Input 62-read TSV: `6db1517b96b5916797400d8bb94ac109ea412421d91698e3aa892603dbb4632e`

Scope: positional matrix tables only. This is not the D1/D2/S2/S3 report and does not include section 5–7 inferential/statistical outputs.
