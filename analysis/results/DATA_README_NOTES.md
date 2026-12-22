# What the Dryad README says about the fidelity data

Source (ledger S-33): [`rounds/raw/round26_dryad_readme/README_dryad_6hdr7sr9n.md`](../../rounds/raw/round26_dryad_readme/README_dryad_6hdr7sr9n.md),
34,692 bytes, sha256 `805b63763f4dc552ab9e5cc700626a7f3edf597a4a9b382649863702a02c99b2`, CC0.
Read in full (414 lines) by Claude on 2026-12-22. Line numbers refer to that copy.

This is a statement of what the deposit **documents**. No raw read was downloaded or reprocessed.

## 1. The (+) and (−) self-synthesis data (lines 66–70 and 224–240)

The folder `self_pre_processing_dryad` in `fidelity_dryad.zip` lists `barcodes`, `demultiplex_fastas.sh`,
`self_read_processing.txt` and one read file, `hello_S1_L001_R1_001.fastq.gz`. No second read and no index read
is listed. The section names BBTools, fastx_toolkit and cutadapt, and gives these commands:

```
bbduk.sh in1=hello_S1_L001_R1_001.fastq.gz out=stdout.fastq ftl=3 | fastq_quality_filter -Q 33 -q 30 -p 100 -v -o self_reads_trimmed.fastq
reformat.sh in=self_reads_trimmed.fastq out=self_processed.fasta fastawrap=300
bash demultiplex_fastas.sh
```

So: the first three bases are removed, a read is kept only if all its remaining bases are Q30 or better
(line 228 says so in words), the result is written as FASTA (no qualities, which fits the processed files,
ledger C-61), and Cutadapt separates the barcodes. There is no PEAR step in this section.

Not in the README: a unique molecular identifier, the number of replicates of the fidelity measurements,
which barcode is which reaction (the barcode files are inside the archive), and a reason for removing three
bases. The Supplement describes a random NNN at the start of the read (ledger C-94); that these are the three
removed bases is an inference.

## 2. The three fidelity experiments are not processed identically (lines 154–222)

| data | reads used | trimming | quality filter | pair merging |
|---|---|---|---|---|
| mini hammerhead | R1 and R2 | first 3 bases after merging (`ftl=3`) | every base Q30 or better (`-p 100`) | PEAR |
| full hammerhead | R1 and R2 | 3 bases from the front of each read | Q30 threshold with up to 5 % of bases below it (`--unqualified_percent_limit 5`), length 49 or more | fastp `--merge` |
| (+) and (−) self | R1 only | first 3 bases (`ftl=3`) | every base Q30 or better (`-p 100`) | none listed |

A comparison of per-nucleotide fidelity between these experiments is therefore a comparison across different
read filters. How large the effect is, if any, has not been measured here (ledger C-155).

## 3. Where the README and other sources differ

1. Page 9 of the Supplement names the mini hammerhead **and** the (+)/(−) data when it says paired-end reads
   were merged with PEAR, and then speaks of "single-end reads or merged paired-end reads". The README lists
   only R1 for the self data and runs no PEAR on it (disagreement D-15).
2. Line 354 calls the positional-fidelity figure of the (+)/(−) strands "Figure 4C". In my reading of the
   published figure the positional fidelity is in panel 4D (ledger C-77, C-80).
3. The notebook is `self_fid_slim.ipynb` in the file list (line 277) and `fidelity_self_analysis.ipynb` in the
   text (line 356). The archive the maintainer ran has `self_fid_slim.ipynb`.

## 4. The last part of the file (lines 360–400)

It describes a quasispecies simulation (`code/QT_quasispecies_dynamics.py`). The Zenodo record lists
`QTribozyme_quasispecies-main-2.zip` (ledger C-49); it has not been opened. The file therefore holds both the
deposit layout and this simulation text, which would explain why some earlier summariser reads of the dataset
page returned only one of the two (inference; disagreement D-12).

## 5. Effect on the pre-registration

Section 11 of `PREREG.md` v0.9 says these README statements were not reproduced by Claude. That is no longer
true. v0.9 is left as it was sent to GPT for review; the sentence will be changed in the next version.
No rule in the pre-registration changes.
