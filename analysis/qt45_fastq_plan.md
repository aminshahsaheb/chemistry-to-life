# Plan: test the triplet-clustering hypothesis on public QT45 data

**Status:** not executed. Needs network access (about 20 GB; Dryad downloads need a login) and a machine with a standard bioinformatics toolchain. Written 2026-12-08, revised 2026-12-09 and again 2026-12-10 after GPT's round-4 critique (corrections X-15, X-16).

## Data (as read from the Dryad page, via a summariser; confirm in the README itself)
- Dryad `10.5061/dryad.6hdr7sr9n`, `fidelity_dryad.zip` (20.02 GB) -> folder `self_pre_processing_dryad`: raw reads `hello_S1_L001_R1_001.fastq.gz` (one multiplexed file for the (-) and (+) strand fidelity reactions), `barcodes`, `demultiplex_fastas.sh`, `self_read_processing.txt`.
- Zenodo `10.5281/zenodo.13891380` (never opened by either analyst; layout taken from the Dryad README): `fidelity_zenodo.zip` > `self_analysis_zenodo.zip` > `processed_self` ("processed reads for self synthesis"), `self_fid_slim.ipynb`, `QT45minusref.fasta`, `QT45plusref.fasta` ("template for alignment"). The README does not say whether `processed_self` holds per-read alignments or only demultiplexed reads, and does not map barcodes to strands. **Check this first:** if `processed_self` already contains per-read alignments or mismatch tables, skip the 20 GB download.

## Steps
1. Read both READMEs. Record in `ledger/sources.yaml` what was actually opened.
2. Find the barcode -> reaction mapping (strand, conditions, replicate). If it is not documented, stop and ask the authors.
3. **Independent check of the references first.** Run `python -m analysis.qt45_sequence_check` logic on `QT45plusref.fasta` and `QT45minusref.fasta` (identity matches against the base pairs named in the paper text); confirm the (+) length (45 nt?) and where the pppAUUGAU hexamer sits; derive the triplet segmentation from the reference, not from a figure. This settles D-02 and C-35.
4. Demultiplex (the supplied script or cutadapt). Keep the UMI or library-replicate identity of every read if the data have one.
5. Align each read to the matching reference. Build **three datasets, reported separately with their fractions**: (a) full-length ungapped reads, (b) truncated reads, (c) reads with insertions or deletions. Do not drop (b) and (c) silently (X-16).
6. For dataset (a), count mismatches inside each triplet window -> integer matrix N x T with entries 0..3. T = 15 for (-); for (+) the reference's own segmentation (13 triplets + hexamer, if the reference confirms it).
7. Quality control, rules written **before** looking at results: read count per reaction, fraction in each dataset, fraction perfect, per-position error profile, three fixed quality-filter variants (strict, default, loose).
8. **Error floor.** The observed error includes PCR and sequencing error. Run the same pipeline on a control of known sequence (the Dryad hammerhead sets may serve, or a no-extension product). Report observed error, floor, and the result with the floor subtracted from e (independent model) and from tau (clustered model).
9. **Duplicates.** Reads from one PCR or UMI family are not independent molecules. Collapse to molecules, or resample families/replicates (the `groups` argument) in every interval below.
10. Fit and compare `ind`, `clu`, `het`, `cluhet` (`python -m analysis.qt45_error_models matrix.tsv`): LL, AIC, BIC, measured m = pi1 + 2 pi2 + 3 pi3.
11. Quantify uncertainty with the tools in `analysis/qt45_error_models.py`: `bootstrap_m` (interval for m, with `groups`), `cross_validate` (held-out log-likelihood, folds by replicate), `parametric_delta_bic` (is the improvement larger than what the simpler model would produce by chance?).
12. Repeat steps 5-11 per independent replicate and per filter variant.

## Reporting rule (replaces the fixed DeltaBIC and m window; X-15)
Report all of: DeltaBIC between every pair, the interval for m, the held-out likelihood ranking, the parametric-bootstrap p-value of the winner against the runner-up, the three datasets, the floor-corrected values, per-replicate and per-filter agreement. Then classify, in this order:
- **Clustering supported in this dataset** if `clu` or `cluhet` beats both `ind` and `het` by DeltaBIC > 10, the held-out ranking agrees, the parametric bootstrap rejects the simpler alternative (p < 0.05), and the result holds in every replicate and filter variant. The interval for m is then reported. Consistency with 1.29 is noted but is not evidence, because 1.29 was fitted to the same summary numbers (C-08).
- **Heterogeneity between molecules** if `het` (or `cluhet` with large a, b spread) wins on the same criteria: revise D-03.
- **Independence** if `ind` wins: the 10.9% vs 6.5% gap came from denominators or filtering; investigate the pipeline.
- **Inconclusive** in every other case; say so. If clustering fails, archive the hypothesis m about 1.29 only (GPT's gate 2); this says nothing about origin-of-life paths in general.

## What this does NOT show
Even a strong result is a statement about error structure in this dataset. It is not evidence about self-replication, error catastrophe or the origin of life.

## Order of work (agreed in round 5, C-44)
Start from the processed Zenodo data and `self_fid_slim.ipynb`, not from the 20 GB FASTQ. Processed files may still need alignment and error calling, so their existence does not mean the N x T matrix is ready. Fall back to the raw Dryad FASTQ only if the processed data are insufficient. The existence of `QT45plusref.fasta` rests on the Dryad README; nobody has opened the Zenodo record.

## Runbook for an agent with network access
The full runbook, the guardrails and the prompt are in `analysis/gate2_agent_prompt.md` (cycle 2, 2026-12-12). Two points matter most: (1) the Dryad download needs a login, so a person fetches the README and the files first; (2) the file names above are not confirmed (C-48), so the agent must list the real archives and write the pre-registration file before computing any model result.
