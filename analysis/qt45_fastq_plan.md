# Plan: test the triplet-clustering hypothesis on public QT45 data

**Status:** not executed. Needs network access (≈ 20 GB) and a machine with a standard bioinformatics toolchain. Written 2026-12-08, revised 2026-12-09.

## Data (as read from the Dryad page, via a summariser; confirm in the README itself)
- Dryad `10.5061/dryad.6hdr7sr9n`, `fidelity_dryad.zip` (20.02 GB) → folder `self_pre_processing_dryad`: raw reads `hello_S1_L001_R1_001.fastq.gz` (one multiplexed file for the (−) and (+) strand fidelity reactions), `barcodes`, `demultiplex_fastas.sh`, `self_read_processing.txt`.
- Zenodo `10.5281/zenodo.13891380` (never opened by either analyst; layout taken from the Dryad README): `fidelity_zenodo.zip` > `self_analysis_zenodo.zip` > `processed_self` ("processed reads for self synthesis"), `self_fid_slim.ipynb`, `QT45minusref.fasta`, `QT45plusref.fasta` ("template for alignment"). The README does not say whether `processed_self` holds per-read alignments or only demultiplexed reads, and does not map barcodes to strands. **Check this first:** if `processed_self` already contains per-read alignments or mismatch tables, skip the 20 GB download.

## Steps
1. Read both READMEs. Record in `ledger/sources.yaml` what was actually opened.
2. Find the barcode → reaction mapping (strand, conditions). If the mapping is not documented, stop and ask the authors.
3. Demultiplex (the supplied script or cutadapt). Keep only full-length reads of the expected product length (45 nt for the new strand; confirm).
4. Align each read to the matching reference (ungapped if the chemistry allows; otherwise record indels separately and exclude those reads from the mismatch matrix, reporting the excluded fraction).
5. For each read, count mismatches inside each triplet window of the product → integer matrix `N × T` with entries 0..3. T = 15 for (−); for (+) the number of added triplets is disputed (13 + one hexamer; see D-02), so build the matrix by the reference's actual segmentation and say so.
6. Quality control: report read count per reaction, fraction full-length, fraction perfect, per-position error profile. Exclude low-quality positions consistently (state the rule before looking at results).
7. Run `python -m analysis.qt45_error_models matrix.tsv` for each strand separately. Report the three fits (LL, AIC, BIC), the measured m = π₁ + 2π₂ + 3π₃, and the best model by BIC.
8. Sequencing error caveat: the observed error includes sequencing and PCR error. Run the same pipeline on a control with known sequence if one exists (the Dryad hammerhead sets may serve), and subtract or at least report that floor.

## Decision rule (write before looking)
- If `clu` wins by ΔBIC > 10 over both `ind` and `het` and the measured m is between 1.1 and 1.5 → hypothesis supported for this dataset; log as C-08 `medium`.
- If `het` wins → heterogeneity between molecules dominates; log and revise D-03.
- If `ind` wins → the 10.9% vs 6.5% gap came from something else (denominators, filtering); investigate the pipeline.
- Anything else → inconclusive; state it.

## What this does NOT show
Even a strong result is a statement about error structure in this dataset. It is not evidence about self-replication, error catastrophe or the origin of life.
