# DATA_INVENTORY (stage A of gate 2, reviewed by Claude, round 11)

**Source:** the raw output of `analysis/stage_a_inventory.py`, run by the human maintainer on 2026-12-12 on a Mac against the downloaded `fidelity_zenodo.zip`; the unchanged output is kept as `analysis/results/DATA_INVENTORY_DRAFT_run1.md` (the script itself writes `DATA_INVENTORY_DRAFT.md`). Nothing was extracted, executed or fitted. Facts are separated from inferences below; anything that needs the notebook text or another direct source is listed as NOT DETERMINED. **The notebook code text (`analysis/results/notebooks/*.code.txt`, written on the maintainer's machine) has not been seen by either analyst yet.**

## 1. Facts (from the script output)
- Archive: `fidelity_zenodo.zip`, md5 `80e57bd2dc2b5eed17f11abb6bb4c71a` = the value on the Zenodo record page (C-49); sha256 `55ef6094a1ec706d34535acd329ef5ddcb9a9ef1adb29b780930efb15eda95ee`; 49 members of which 31 are macOS metadata (`__MACOSX/`, `._*`, `.DS_Store`); 755.7 MB uncompressed.
- Two analysis folders: `self_analysis_zenodo/` (QT45 self-synthesis: `processed_self/` with 7 FASTA files, `QT45plusref.fasta` 87 bytes, `QT45minusref.fasta` 88 bytes, notebook `self_fid_slim.ipynb` with 17 code cells) and `HHz_analysis_zenodo/` (hammerhead: `processed_HHz/` with 4 FASTA files, `p10HHp1.fasta` 73 bytes, notebook `HHz_fid_slim.ipynb` with 8 code cells). Both folders also hold `.ipynb_checkpoints` copies of their notebooks (the sizes differ slightly from the notebooks: 149184 vs 148987 and 74835 vs 75916 bytes).
- The processed files are FASTA (header line plus sequence), a format that carries no per-base quality scores.
- `processed_self/` (3,778,487 records in the 7 files; first three headers of every file have the standard MiSeq form `M07087:149:000000000-L37P9:1:<tile>:<x>:<y> 1:N:0:1`, the same instrument, run and flowcell in all seven files):

| file | records | min / median / max length | most common lengths (length: count) |
|---|---|---|---|
| `QTplusby5TU_def.fasta` | 379221 | 83 / 87 / 87 | [(87, 267911), (86, 107252), (84, 2955), (85, 1102), (83, 1)] |
| `QTplusby5TU_defhex.fasta` | 426394 | 84 / 87.0 / 87 | [(87, 329286), (86, 95721), (84, 816), (85, 571)] |
| `QTminusbyQT_def.fasta` | 556101 | 32 / 87 / 87 | [(87, 427008), (86, 128203), (85, 461), (84, 418), (35, 5)] |
| `QTplusbyQT_defhex.fasta` | 966312 | 83 / 86.0 / 87 | [(86, 572606), (87, 379304), (84, 7837), (85, 6564), (83, 1)] |
| `QTminusbyQT_NNN.fasta` | 452445 | 34 / 87 / 87 | [(87, 344856), (86, 104539), (84, 2333), (85, 707), (83, 4)] |
| `QTminusby5TU_def.fasta` | 518918 | 38 / 87.0 / 87 | [(87, 404060), (86, 113964), (85, 560), (84, 332), (83, 1)] |
| `QTminusby5TU_NNN.fasta` | 479096 | 83 / 87.0 / 87 | [(87, 374707), (86, 102368), (85, 1388), (84, 632), (83, 1)] |

  The two lengths 86 and 87 together make up 98.5% to 99.8% of the records of every file. In six files 87 is the most common length (70.6% to 78.2% of records) and 86 holds 21.4% to 28.3%; in `QTplusbyQT_defhex.fasta` 86 is the most common (59.3%) and 87 holds 39.3%. Four files have a few short records (minimum length 32 to 38).
- `processed_HHz/` (a different instrument, `VH01029:230:AAFKYG2M5`, with dual-index sequences in the header, e.g. `ATCTGGTA+AGATCTCG`):

| file | records | min / median / max length | most common lengths (length: count) |
|---|---|---|---|
| `HHbyQT_def_FL.fasta` | 215705 | 47 / 76 / 107 | [(76, 86573), (101, 57180), (73, 43654), (100, 2375), (53, 2286)] |
| `HHby5TU_def_FL.fasta` | 127242 | 47 / 76.0 / 105 | [(76, 114175), (73, 7126), (101, 1803), (75, 1210), (77, 395)] |
| `HHby5TU_NNN_FL.fasta` | 544025 | 47 / 76 / 107 | [(76, 331987), (73, 155403), (77, 11399), (101, 10486), (53, 6640)] |
| `HHbyQT_NNN_FL.fasta` | 657608 | 49 / 73.0 / 106 | [(76, 262175), (73, 251658), (58, 60514), (53, 21911), (52, 13425)] |

- References: `QT45plusref` and `QT45minusref` are each **74 nt**, not 45. They share a 15-nt 5' prefix `GGGCUGCCAACCGGG` and a 17-nt 3' suffix `CGGGUCGGCAUGGCAUC`; the 42-nt cores between them are reverse complements of each other. `p10HHp1` (64 nt) carries the same tags (`CUGCCAACCGG`, `GGGUCGGCAUGGCAUC`).
- QT45plusref: the 45-nt window at 1-based positions 14 to 58, `GGCAGGGCAGCGCAGUCGGACAUUGAUAACGGAAUCGAGCCCGCC`, reproduces all 14 base identities named in the paper text (best of 60 windows; runner-up 8; none of 2000 composition-preserving shuffles reached 14, 95th percentile 10; Monte-Carlo p = (1+0)/(2000+1), about 0.0005, to be read as 'fewer than about 1 in 2000', never as zero). The hexamer `AUUGAU` sits at window positions 22 to 27 (A22, U27 as in the paper's "A22-U27"), and G25, C30 also match. In QT45minusref the best window (on the reverse-complement strand) also reproduces 14 of 14 and differs from the plus window only at position 1 (C instead of G), a position the paper identities do not constrain. (`tests/test_numbers.py::test_real_reference_window_matches_paper_identities_and_triplets`.)
- Tiling that window as 7 triplets, the hexamer, 6 triplets gives 13 distinct triplets, 5' to 3': GGC AGG GCA GCG CAG UCG GAC | AUUGAU | AAC GGA AUC GAG CCC GCC (the minus-derived window gives CGC instead of GGC at the start). These are exactly the 13 triplets GPT read from the Fig. 4 image in round 4 (C-26); this is an illustration of how specific the list is, not a p-value: a uniformly random 13-subset of the 64 triplets would equal it with probability 1/C(64,13), about 7.6e-14, but that null does not model how the list was read or how the sequence arose (C-67). GPT's block order is the reverse of this 5' to 3' order, and concatenating its blocks as drawn gives a sequence that is not the reference (9 of 45 positions identical), which is why the earlier concatenated sequence failed the identity check.

## 2. Inferences (not evidence)
- The file names suggest `QTplus`/`QTminus` = strand made, `by5TU`/`byQT` = polymerase (an earlier ribozyme or QT45), `NNN`/`def`/`defhex` = triplet pool (all 64, a defined set, a defined set with the hexamer). Which reaction and which paper number (92.6, 94.1, 10.9, 43.4 %) each file is, is NOT determined.
- The processed records are single reads 1 (`1:N:0:1`); the 86 and 87 nt read lengths against the 74 nt references mean the reads carry about 12 to 13 extra nucleotides (barcode, primer or a UMI are all possible); alignment with indels must come before mismatch counting because 21 to 59 % of the records are one nucleotide shorter than the longest.
- All seven files come from one sequencing run, so each condition appears once in the archive and no replicate pair is visible; this does not exclude replicates elsewhere (Dryad raw data).

## 3. NOT DETERMINED (needs the notebook code text or the Dryad README, with a quote)
- which file belongs to which reaction and to which paper number;
- number of independent library replicates (none visible in the archive);
- whether a UMI or molecule id is in the sequence (none visible in the first three headers of each file);
- whether duplicates of one molecule can be identified;
- what the notebook applies to the processed files (cleaning, reverse complement, selection, alignment, pileup), what the extra 12 to 13 nt are, and the quality filter and FASTQ-to-FASTA step as the authors state it.

## 4. Consequences for stage B
- No per-base quality in the processed files: quality-score variants (Q20, Q25, Q30) cannot be run on them (C-54); only alignment, length and indel variants.
- D-02 (the 13-triplet list) is resolved by the reference (C-60, pending GPT's independent reproduction).
- A first real-data step that resolves identity and validates the pipeline, proposed for the pre-registration: reproduce the paper's four headline numbers per file from the processed reads, to learn which file is which, before any model comparison.
