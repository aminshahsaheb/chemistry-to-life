# TRACK_A (draft written by analysis/track_a_authors_filter.py)

The authors' own filter (self_fid_slim.ipynb cells 1-2) applied to the processed FASTA files. No model, no per-read error matrix.
All records of every file were read.

- zip: `fidelity_zenodo.zip`, md5 `80e57bd2dc2b5eed17f11abb6bb4c71a`, sha256 `55ef6094a1ec706d34535acd329ef5ddcb9a9ef1adb29b780930efb15eda95ee`
- constants copied from the notebook: LEFT `GATGCCATGCCGACCC` (line 80), RIGHT `CGGTTGGCAGCCC` (line 81), kept length 74 (line 104)
- notebook 'correct_sequence' equals the reference file in the archive: minus True, plus True (None = reference not found)

| file | strand | reads | kept (both primer sites exact, 74 nt) | kept share | perfect | perfect / kept | perfect / all reads | registered prediction (C-70) | within rounding |
|---|---|---|---|---|---|---|---|---|---|
| `QTminusby5TU_NNN` | minus | 479096 | 421907 | 0.8806 | 75322 | 0.1785 | 0.1572 |  |  |
| `QTminusby5TU_def` | minus | 518918 | 490992 | 0.9462 | 79348 | 0.1616 | 0.1529 |  |  |
| `QTminusbyQT_NNN` | minus | 452445 | 329796 | 0.7289 | 35871 | 0.1088 | 0.0793 | 0.109 | yes |
| `QTminusbyQT_def` | minus | 556101 | 510723 | 0.9184 | 44622 | 0.0874 | 0.0802 |  |  |
| `QTplusby5TU_def` | plus | 379221 | 257706 | 0.6796 | 35953 | 0.1395 | 0.0948 |  |  |
| `QTplusby5TU_defhex` | plus | 426394 | 362944 | 0.8512 | 66291 | 0.1826 | 0.1555 |  |  |
| `QTplusbyQT_defhex` | plus | 966312 | 168964 | 0.1749 | 73343 | 0.4341 | 0.0759 | 0.434 | yes |

Reading guide (not interpretation): 'kept' reads are those with both primer sites exact and an extracted span of exactly 74 nt; the authors' perfect fraction is perfect / kept. Reads with a mismatch in a primer site, or an indel that changes the length, are dropped by the filter, so the denominator is not all reads. Nothing here says anything about triplet clustering.
