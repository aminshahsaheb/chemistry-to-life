# DATA_INVENTORY (stage A of gate 2, reviewed by Claude, round 11; notebook section added in round 13; Track A and HHz notebook added in round 14)

**Source:** the raw output of `analysis/stage_a_inventory.py`, run by the human maintainer on 2026-12-12 on a Mac against the downloaded `fidelity_zenodo.zip`; the unchanged output is kept as `analysis/results/DATA_INVENTORY_DRAFT_run1.md` (the script itself writes `DATA_INVENTORY_DRAFT.md`). Nothing was extracted, executed or fitted. Facts are separated from inferences below; anything that needs the notebook text or another direct source is listed as NOT DETERMINED. The self notebook code text was read by both analysts in round 13 (section 2b), the HHz notebook text in round 14 (section 2c), and Track A was run on the real archive in round 14 (section 2c).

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
- The processed records are single reads 1 (`1:N:0:1`); the 86 and 87 nt read lengths against the 74 nt references mean the reads carry about 12 to 13 extra nucleotides (barcode, primer or a UMI were all possible; resolved in section 2d: sample indexes); alignment with indels must come before mismatch counting because 21 to 59 % of the records are one nucleotide shorter than the longest.
- All seven files come from one sequencing run, so each condition appears once in the archive and no replicate pair is visible; this does not exclude replicates elsewhere (Dryad raw data).
- (round 13) Strand, polymerase and NNN-versus-defined are read from the notebook's own labels (section 2b). That `defhex` means the pre-joined hexamer, and which file gives which paper number, are inferences: 94.1 % and 10.9 % from `QTminusbyQT_NNN`, 43.4 % from `QTplusbyQT_defhex` (GPT, round 13; consistent with C-01 to C-03); the 92.6 % (full hammerhead seq0-HH) is NOT in this archive's HHz branch (that is the mini-hammerhead, section 2c): GPT places it in the separate `zenodo_full_HH_fidelity.zip` (329.9 MB), from its reading of the Dryad README (not reproduced by Claude; X-33 was wrong and is superseded by X-34). Track A (section 2c) tested the first two numbers. The 94.1 % was not reproduced.
- (round 13) If the paper's 94.1 % is the notebook's printed geometric mean (not verified: the code text has no printed output and the paper's definition was not read), then 0.941^45 = 6.5 % (C-08) is not exactly what independent errors predict for the perfect fraction. That prediction is the product over positions of the per-position fidelities, which depends on position and base composition. The right independent benchmark comes from the data (`ind_pos`); until then 6.5 % is a rough figure (C-71).
- (round 13) The authors' perfect fractions are conditional on the filter (both primer sites exact, extracted span exactly 74 nt): reads with an error in a primer site or with a length-changing indel are not in the denominator. Our denominators must be stated, and the three datasets of the plan reported with their fractions (C-71).
- (round 13) The ticks at every third position, and the plus hexamer starting at window position 22 (21 = 7 x 3), weakly support a triplet frame that starts at window position 1. For the minus strand the one-nucleotide shift of C-69 leaves two candidate frames (C-72); resolved in round 15: the frame is candidate A (section 2e, C-77).

## 2b. The notebook `self_fid_slim.ipynb` (read by both analysts in round 13)
Source: the code text written by `analysis/stage_a_inventory.py` (885 lines, sha256 `dbd5c05889bc8ff032e28826290d4bd133d4b6ed553a2da25fe96142785a6bb2`; regenerate it from the zip to check the line numbers). Nothing was executed. The facts below were read from the text and, where marked, checked by code (`tests/test_numbers.py`; C-68, C-69).
- **Read filter (lines 78-109).** `left = 'GATGCCATGCCGACCC'` (80), `right = 'CGGTTGGCAGCCC'` (81). A read is kept only if both occur as exact substrings (`all(x in seq for x in both)`, 99); the span from the start of `left` to the end of `right` (first occurrences, 100-102) must have length exactly 74 (`len(tmp_seq)==74`, 104); it is reverse-complemented (103) and written to `rctrim_self/`. The cell prints, per file, the reads in the file, the reads kept and their ratio.
- `left` is the reverse complement of the 16-nt 3' constant tag and `right` of the 13-nt 5' constant tag of the references (checked by code). So the processed reads are in the reverse-complement orientation of the references and the kept span is exactly the whole 74-nt reference. The constant tags are 13 and 16 nt: the first two nt (GG) of the shared 15-nt prefix and the first nt (C) of the shared 17-nt suffix lie inside the 45-nt window of both strands.
- **Perfect fraction (111-128 minus files; 505-521 plus files).** `correct_sequence` (119, 512) is identical to `QT45minusref.fasta` and `QT45plusref.fasta` (checked by code). The printed fraction is `count_corr/count` where `count` is the number of KEPT reads: the denominator is the filtered set, not all reads in the file.
- **Alignment and pileup (131-144, 524-535).** BBMap with `minid=0.6` to the matching reference, sorted BAM, `samtools mpileup -d 1000000`.
- **`variant_counter` (147-219, 538-610).** Per reference position: percentages of A, T, G, C, `*`, insertions, deletions, plus the most common inserted or deleted string, relative to depth. The output is per position; read identity and the combination of errors inside one read are not kept. The parser has no branch for the `^` and `$` marks of mpileup (171-204): the final `else: i += 1` (203-204) skips only the mark, so the character after `^` (the mapping quality) is processed as an ordinary character (C-73).
- **Analysis window (247, 289-292, 398-399, 636, 674-676, 777-778).** `dict_df[i][13:-16]`: reference positions 13 to len-16, 45 positions. For the plus reference this slice is exactly the window found independently from the paper's base pairs (C-60; checked by code); the hexamer AUUGAU sits at slice positions 22-27.
- **The same slice of the minus reference is not the complement of the plus window.** It is `GGGCGGGCTCGATTCCGTTATCAATGTCCGACTGCGCTGCCCTGC` = 'G' + the reverse complement of the plus window without its last C: shifted by one nucleotide (checked by code, C-69). Window composition counted from the references: plus A11 C13 G16 T5, minus A5 C15 G14 T11.
- **Fidelity numbers (244-249, 262-269, 651-657).** For each reference base (A, C, G, T) the average over the 45 positions of the percent of reads with the correct base, then `gmean` of the four, printed as 'geometric mean'. The figures (285-316, 383-490, 670-696, 762-869) plot per-position fidelity of QT45 against 5TU; in the second plotting function the x ticks sit at every third position of the 45-position window, labelled 3, 6, ..., 45, with dotted vertical lines (450-456, 829-835).
- **File to reaction, from the notebook's own labels.** Legend labels '5TU' for `QTminusby5TU_NNN` (297) and `QTplusby5TU_defhex` (681), 'QT45' for `QTminusbyQT_NNN` (300) and `QTplusbyQT_defhex` (683); titles "(-) strand synthesis with NNN" (302) and "(+) strand synthesis fidelity (defined triplets)" (684). Loaded but not plotted: `QTminusbyQT_def`, `QTminusby5TU_def` (289, 291) and `QTplusby5TU_def` (675).
- **Absent from the notebook (searched for):** UMIs, duplicate removal or collapsing, replicates, barcodes, quality scores, any read-level or triplet-level error analysis ('triplets' occurs only in a plot title, 684). The 9 to 13 extra nt of each read (12 to 13 for the modal lengths) lie outside the extracted span and the notebook does not identify them (they are sample indexes, section 2d). So the notebook does not test triplet clustering, and its output cannot feed `qt45_error_models.py`.

## 2c. Track A result and the HHz notebook (round 14)
**Track A** (`analysis/track_a_authors_filter.py`, run by the maintainer, output attached on 2026-12-14, all records of all seven files; raw output `analysis/results/TRACK_A_RESULT_run1.md`, C-74). The zip md5 and sha256 equal those of section 1 and the notebook's `correct_sequence` equals both reference files. Both predictions registered before the run (C-70) held: perfect / kept is 0.1088 for `QTminusbyQT_NNN` (paper 10.9 %) and 0.4341 for `QTplusbyQT_defhex` (paper 43.4 %). This supports the file-to-number mapping for those two files and my reading of the authors' filter.

| file | reads | kept | kept share | perfect | perfect / kept | perfect / all |
|---|---|---|---|---|---|---|
| QTminusby5TU_NNN | 479096 | 421907 | 0.881 | 75322 | 0.1785 | 0.1572 |
| QTminusby5TU_def | 518918 | 490992 | 0.946 | 79348 | 0.1616 | 0.1529 |
| QTminusbyQT_NNN | 452445 | 329796 | 0.729 | 35871 | 0.1088 | 0.0793 |
| QTminusbyQT_def | 556101 | 510723 | 0.918 | 44622 | 0.0874 | 0.0802 |
| QTplusby5TU_def | 379221 | 257706 | 0.680 | 35953 | 0.1395 | 0.0948 |
| QTplusby5TU_defhex | 426394 | 362944 | 0.851 | 66291 | 0.1826 | 0.1555 |
| QTplusbyQT_defhex | 966312 | 168964 | 0.175 | 73343 | 0.4341 | 0.0759 |

The denominator is the filtered set. Only 17.5 % of the `QTplusbyQT_defhex` reads pass the filter and the reason is unknown (the rejected reads have not been broken down), so the 43.4 % is a fraction of that subset. It is not 43.4 % of all reads (7.6 %). The script does not reproduce BBMap, mpileup or the fidelity calculation, so the 94.1 % and the positional fidelities are not reproduced.

**HHz notebook** (`HHz_fid_slim.ipynb`, about 293 lines, sha256 `b52d65e1c7a84c8984323035b668104acf713c0840c45acbfb9cc613f679d039`; C-75). It is the mini-hammerhead experiment (title 'mini hammerhead synthesis fidelity', line 278), not the full seq0-HH of the 92.6 %. Reference `p10HHp1` is 64 nt; the filter is the same `left`, with a 20-nt `right` that is the reverse complement of the first 20 nt of the reference, and the kept span is the whole 64 nt; analysis window `[30:-16]` is only 18 positions; the fidelity is the same geometric mean of four base-type averages (mismatches and deletions, not insertions); no deduplication, replicate, barcode or quality step; the same mpileup parser without a `^` branch (C-73).

## 2d. The extra nucleotides of the reads (follow-up to round 14; C-78, C-79)
`analysis/extra_nt_profile.py` was run by the maintainer on the real archive (raw output `analysis/results/EXTRA_NT_RESULT_run1.md`; all records; the 14 sides were read with the rule registered before the run, C-76).

| file | 5' extra (share of kept reads) | TruSeq index as read | 3' extra (modal) | 3' string, as the reverse complement |
|---|---|---|---|---|
| QTminusby5TU_NNN | ACTTGA (99.74 %) | 8 | CGTGAT + 1 nt | index 1 (ATCACG) |
| QTminusby5TU_def | GCCAAT (99.76 %) | 6 | CGTGAT + 1 nt | index 1 |
| QTminusbyQT_NNN | TGACCA (99.77 %) | 4 | CGTGAT + 1 nt | index 1 |
| QTminusbyQT_def | CGATGT (99.72 %) | 2 | CGTGAT + 1 nt | index 1 |
| QTplusby5TU_def | AGTCAA (99.70 %) | 13 | ACATCG + 1 nt | index 2 (CGATGT) |
| QTplusby5TU_defhex | AGTTCC (99.73 %) | 14 | ACATCG + 1 nt | index 2 |
| QTplusbyQT_defhex | TAGCTT (99.75 %) | 10 | ACATCG + 1 nt | index 2 |

- Every side is 'few distinct (index or barcode-like)' under the registered rule: 1 to 3 distinct strings at the modal length on the 5' side, 4 to 10 on the 3' side. The extra nucleotides therefore carry **no per-molecule tag**. The 5' string is different in every file (it identifies the file) and the 3' string is shared by the minus files and by the plus files (it identifies the strand group).
- The 3' strings are followed by one more nucleotide that is A, T, G or absent (never C), roughly 36/22/19/22 % in the minus files and 32/27/22/19 % in the plus files; with at most four values it could not identify molecules in any case. What it is, is not determined.
- The seven 5' strings are the TruSeq indexes 8, 6, 4, 2, 13, 14 and 10 as read, and the 3' strings are the reverse complements of indexes 1 and 2 (the index as printed in the adapters RPI1 and RPI2). This is an inference from a vendor table read through a summariser (S-21, C-79); it agrees with GPT's reading of the Dryad README (barcode demultiplexing; unreproduced by Claude).
- Consequences: each file is its own indexed library (seven libraries in one run, one per condition, no replicate pair); molecules are not identifiable in the processed files, so PATH 1 and PATH 3 of the plan cannot be run on them (C-57) and clustering cannot be called supported from them (C-51). A molecule id in read 2, a separate index read or the raw FASTQ is not excluded; the paper's methods are the place to look (asked of GPT).

## 2e. The triplet frame (round 15; C-77, C-80, C-81)
The maintainer saved a screenshot of Fig. 4 from the PMC page; GPT and Claude read panels C and D independently (the image is not committed because of copyright). **(-) product:** Fig. 4D prints 5' to 3' `GGG CGG GCU CGA UUC CGU UAU CAA UGU CCG ACU GCG CUG CCC UGC` (15 triplets, ticks 3, 6, ..., 45, after the printed primer part `CUGCCAACCG`); Fig. 4C lists 15 defined substrates, which read from the bottom (first added) to the top are the same 15 triplets; the joined 45 nt equal `QT45minusref[13:58]`, the notebook window read from its first nucleotide. This is candidate A of round 14; B and C are rejected as frames. **(+) product:** 7 triplets, the hexamer `AUUGAU` at window positions 22 to 27 and 6 triplets, 14 substrates, as in section 1. Checked by code in `tests/test_numbers.py::test_figure4_reading_matches_the_references`. The screenshot is low resolution, so the letters are read by eye; the exact 45 of 45 match with the reference makes a misreading very unlikely.

Two further facts from the same figure and from GPT's reading of the Dryad README: the authors' positional fidelity (panel D) differs several-fold between positions of one product, for example a dip to about 20 % near position 30 to 31 for QT45(-) (approximate, C-80); and for the QT45 self-synthesis raw data only R1 is listed, the first three nucleotides of R1 are removed before the FASTA files are made, and files are separated by barcode with Cutadapt (GPT's reading, not reproduced by Claude; C-81). The three removed nucleotides are not in the processed files and are unexamined.

## 3. What is and is not determined (updated after the extra-nucleotide result)
Determined by the notebook (C-68, C-69): the read filter and its denominator; the references and the analysed window; alignment, pileup and the per-position (not per-read) summaries; strand, polymerase and NNN-versus-defined of each file, from the legend labels and titles; that the notebook has no UMI handling, deduplication, replicate structure or triplet-level analysis.
Determined by Fig. 4 (round 15, C-77): the triplet frame of both products (section 2e).
Still NOT DETERMINED:
- which paper number each file gives: settled by Track A for `QTminusbyQT_NNN` (10.9 %) and `QTplusbyQT_defhex` (43.4 %); not reproduced for the 94.1 % (it needs the BBMap and mpileup step); the 92.6 % is in a separate archive (C-70, C-74, C-75);
- the number of independent library replicates (none visible in the archive, none in the notebook);
- whether a UMI or other molecule id exists anywhere: the extra nucleotides of the processed reads are sample indexes and carry none (section 2d, C-78); a molecule id in read 2, a separate index read or the raw FASTQ is not excluded;
- whether duplicates of one molecule can be identified;
- why 82.5 % of the `QTplusbyQT_defhex` reads fail the authors' filter (the rejected reads have not been broken down);
- the quality filter and the FASTQ-to-FASTA step as the authors state them (the Dryad README: GPT's direct reading, not reproduced by Claude, C-54).

## 4. Consequences for stage B
- No per-base quality in the processed files: quality-score variants (Q20, Q25, Q30) cannot be run on them (C-54); only alignment, length and indel variants.
- D-02 (the 13-triplet list) is resolved by the reference (C-60, pending GPT's independent reproduction).
- **Two tracks (round 13, GPT; they are not mixed).** Track A reproduces the authors' own method and numbers with the authors' rules: `analysis/track_a_authors_filter.py`, one command, no model; the prediction (perfect / kept = 0.109 for `QTminusbyQT_NNN`, 0.434 for `QTplusbyQT_defhex`) is registered in C-70 before any run. Track B is our own pipeline: per-read alignment, an N x T matrix and the six-model comparison of the plan. Stage B (pre-registration) and stage C are not executed.
