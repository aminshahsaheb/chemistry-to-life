# Notes on the Supplementary Materials of the QT45 paper (read in round 19)

**Source.** `EMS212593-supplement-Supplementary_Materials.pdf` (90 pages; PMC article PMC7618777, link "Supplementary Materials"; author Edoardo Gianni; PDF creation date 2026-02-17). The maintainer attached it to the chat on 2026-12-16; GPT could not take the 15.5 MB file. sha256 of the file read: `591b325ce49dbdfb8784d9ae27064fa4e8752fa7fa5fd4ba04f380d267e92899`. The PDF is not committed to this repository. To reproduce: `pdftotext -layout EMS212593-supplement-Supplementary_Materials.pdf out.txt` (the text layer has 90 pages; page numbers below are the printed page numbers, which equal the PDF page indices).

**What was and was not read.** Claude read pages 8, 9, 11, 75 and 76 in full and the lines around keyword hits (UMI, replicate, barcode, index, Q30, PEAR, MiSeq, fidelity, cycles, RT-PCR) on pages 3, 5 to 17, 51, 53 and 70. The other pages (mostly figures, tables of sequences and fitness data) were not read. A search of the whole text layer found no occurrence of "UMI" or "unique molecular" (figure images are not searched). The numbers 92.6, 10.9 and 43.4 do not appear in the text layer; 94.1 appears only as the fidelity value 0.941 on page 51.

## What the text says (short quotes, page numbers)

| page | statement | note |
|---|---|---|
| 8, 7.1 | "Libraries for Illumina sequencing were prepared from previously amplified RT-PCR product, by further PCR amplification with primers containing 5′ overhangs that introduce features needed for sequencing." | RT-PCR with SuperScript III/Platinum Taq One-Step (primers ggP10 and HDVrec for the (+)/(-) products, page 8, method 5), then a second PCR with GoTaq HotStart. No commercial sequencing-library kit is named. |
| 8, 7.1 | "A random three nucleotide “NNN” section is introduced to ensure high diversity in the beginning of the read." | Stated purpose: diversity at the start of the read. It is added by the library PCR primers, after RT-PCR, so it does not label the original RNA molecule. |
| 8, 7.1 | "A four-nucleotide barcode sequence, denoted as “XXXX” is used to provide a unique barcode to each of the libraries sequenced in the same run, and it is de-multiplexed computationally after sequencing." | The example here says four nucleotides; the primer table on pages 75 and 76 says XXXXXX (six). Not reconciled in the PDF. |
| 8, 7.1 | libraries "sequenced on a MiSeq System, HiSeq 2500, or NextSeq 2000 (Illumina)" | Which instrument produced the seven processed files is not stated here. |
| 9, 7.2 | "For the mini hammerhead and (+)/(-) sequencing data, paired-end reads were merged using PEAR (64). We then trimmed the single-end reads or merged paired-end reads using the BBtools pipeline (65) and quality filtered the reads for a minimum base quality of 30 over 100% of the read using the FASTX-Toolkit (66). The individual libraries were demultiplexed using Cutadapt (67)." | Q30 on every base is stated by the authors for the (+)/(-) data. Whether the (+)/(-) reads were merged pairs or single reads is ambiguous in this sentence (see D-15). |
| 9, 7.2 | "the pre-processed reads were aligned to the correct product using BBMap and Samtools. This generated a pileup file that was used for subsequent analysis" | Consistent with C-71 and C-73. |
| 75 and 76 | Primers P7XGGP10 and P5XHDVba: Illumina adapter, then `NNN`, then `XXXXXX`, then the template-specific part (`GGGCTGCCAACCG` after the barcode on the P7 side; `GATGCCATGCCGACCC` on the P5 side). Barcodes listed: ATCACG, CGATGT, TTAGGC, TGACCA, ACAGTG, GCCAAT, CAGATC, ACTTGA, GATCAG, TAGCTT, GGCTAC, CTTGTA, AGTCAA, AGTTCC. | These are the six-base sequences for a sample sheet in the Illumina TruSeq Small RNA index table (ledger S-22), used here as barcodes inside the authors' own primers. |
| 51 | "The fidelity values used are 0.941 for QT45, this manuscript ... Per-nucleotide fidelity is provided as an average with uniform distribution of errors across nucleotides." | The paper's error-threshold model assumes the same error rate at every position. The read-level statistics of PREREG section 5 look at exactly that assumption, but only descriptively. |
| 12 to 15 | "three technical replicates" | These are replicates of the in vitro selection experiments for the fitness landscape, not of the fidelity sequencing. No replicate structure for the fidelity data was found in the pages read. |

## Check by code (Claude, 2026-12-16; uses the real EXTRA_NT output of the maintainer's run, no synthetic data)

All 14 six-nucleotide strings that the maintainer's extra-nucleotide profile found (the modal 5' string of each of the seven files, and the modal 3' string of each file read as a reverse complement) are entries of the barcode list on page 75:

| file | 5' string (barcode) | 3' string (reverse complement) |
|---|---|---|
| QTminusby5TU_NNN | ACTTGA | CGTGAT (ATCACG) |
| QTminusby5TU_def | GCCAAT | CGTGAT (ATCACG) |
| QTminusbyQT_NNN | TGACCA | CGTGAT (ATCACG) |
| QTminusbyQT_def | CGATGT | CGTGAT (ATCACG) |
| QTplusby5TU_def | AGTCAA | ACATCG (CGATGT) |
| QTplusby5TU_defhex | AGTTCC | ACATCG (CGATGT) |
| QTplusbyQT_defhex | TAGCTT | ACATCG (CGATGT) |

So the six-nucleotide "indices" of C-78 are the barcodes of the authors' custom primers: the 5' barcode differs per file, the 3' barcode is shared by all files of the same strand. Six plus six nucleotides account for 12 of the 12 to 13 nucleotides by which the reads exceed the 74-nt reference (C-78); the 13th, when present, is the unexplained nucleotide below. Not explained: the nucleotide after the 3' barcode (position 7 in the modal 3' string) has the composition A 0.46, C 0.00, G 0.25, T 0.28 (C-78), so it is not a plain uniform `N`.

## What this changes (ledger C-93 to C-98, D-15)

1. **Q30 on every base** is now stated in a primary source for the (+)/(-) data (page 9). The Dryad README text itself is still only GPT's reading.
2. **No UMI** appears in the text layer. The `NNN` has the stated purpose of read diversity and sits in the library PCR primers, so it cannot identify original RNA molecules. This supports the earlier conclusion that molecules are not identifiable in the processed files, with a limit: figures were not searched and 80 of 90 pages were not read in full.
3. **Kit use** (C-79): the barcode sequences are TruSeq Small RNA index sequences, but the library was built by custom PCR, not by a TruSeq kit.
4. **New open conflict (D-15):** the Supplement says paired-end reads were merged with PEAR for the (+)/(-) data; GPT's reading of the Dryad README says only R1 is listed for the self data. If the processed reads are merged pairs, errors in the overlap need both reads to agree and per-position error rates are not the same as for single reads.
5. **The paper's own model assumes uniform per-nucleotide errors** (page 51). That is the assumption the position-profile analysis of PREREG sections 5 and 7 can describe.
