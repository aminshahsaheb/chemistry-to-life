# analysis/

All scripts are plain Python (numpy, scipy). Every number quoted in `PROJECT_STATE.md` is reproduced by a test in `tests/`.
Run from the repository root: `python -m analysis.<module>`.

| module | what it does | label |
| --- | --- | --- |
| `eigen_threshold.py` | exact and approximate Eigen threshold, L_max, thresholds from measured perfect fractions | model |
| `poisson_loading.py` | Poisson loading of vesicles, joint presence, empty daughters after a split | model |
| `triplet_cluster_fit.py` | triplet-clustering hypothesis (m), mixture example | hypothesis |
| `price_check.py` | multilevel Price identity on synthetic data (weights n_k/n) | accounting identity |
| `multilevel_sim.py` | cooperator–parasite–compartment toy with composition memory s | toy model |
| `qt45_error_models.py` | compares independent / triplet-cluster / heterogeneity / clustered+heterogeneous error models and the position-specific `ind_pos` / `clu_pos` (retired as the primary test, C-84) on read-level counts; bootstrap interval for m (group-aware), cross-validated likelihood, parametric bootstrap (family-aware) | tool, validated on synthetic data only |
| `within_triplet_test.py` | read-level statistic: observed against expected error pairs inside triplets, given each read's number of errors and the 45 pooled rates (exact null moments, frame-shifted controls), a cross-block spread D (observed/expected pairs between different triplets, exact expectations, pseudocount, no pair dropped) with its own exact null, a numbers-only descriptive report and the inactive proposed labels, plus an exact sampler of the conditional law; synthetic validation only, no real reads | model |
| `d_null_calibration.py` | pilot calibration table of D against its fixed-rate and refit nulls on synthetic scenarios (GPT's class specifications, hexamer scenarios); `python3 -m analysis.d_null_calibration`; no real reads | experiment |
| `parity_replicates.py` | the parity profile on K independent matrices against the refit null of D (C-116); `python3 -m analysis.parity_replicates --N 50000 --K 8 --B 250 --seed 31000` (about 3 minutes); `--csv PATH` writes one row per matrix (`results/parity_replicates_N50k_B250.csv` holds the 8 matrices of C-116); `--design matched --rate R` keeps the hot/cold ratio 30 and sets the marginal rate to R, `--design independent --rate R` is the control (`results/matched_design_*.csv`, C-127) |
| `null_sampler_crosscheck.py` | compares an external null sampler's stored draws with the exact sampler of `within_triplet_test.py` on the same dumped error matrix (C-120); `python3 -m analysis.null_sampler_crosscheck --matrix M.bin --N 50000 --external-null NULL.txt` |
| `alignment_signature.py` | slow exhaustive reference for the S2 alignment rule (PREREG v0.8): all optimal alignments, shift classes, representative; `--tally` reproduces the counts of C-131 and C-132 (about 2.5 minutes), `--write-vectors DIR` writes the 200 test vectors for an independent aligner (C-133, C-140); the output has nine columns, including four window sensitivities (C-139); outputs in `analysis/results/alignment_test_vectors*.tsv` and `alignment_tally_round24.txt` |
| `results/ALIGNMENT_SPEC.md` and `results/blind_aligner_round25/` | the code-free specification of the S2 classes and a blind re-implementation written from it and the input vectors alone by a fresh agent; its output equals the reference output byte for byte on all 200 vectors, same model family (C-143); CI runs both |
| `make_figures.py` | regenerates the four figures and the social-preview card in [`../figures/`](../figures) from the ledger and result files; `python3 -m analysis.make_figures` (needs matplotlib) |
| `triplet_scenarios.py` | 21 synthetic scenarios plus three (+) hexamer scenarios, minus or plus geometry (independent with rate differences, read heterogeneity, triplet dependence, proximity dependence, floor, frame-shifted dependence, whole-triplet errors, GPT's hidden read classes, parity profiles, low-rate independent errors) used to validate that statistic and to show where the old `ind_pos` vs `clu_pos` pair fails; `python3 -m analysis.triplet_scenarios` | experiment |
| `qt45_sequence_check.py` | tests a candidate QT45 sequence against the base pairs named in the paper text (independent of the figure the candidate came from), with a shuffle null; `scan_windows` finds the 45-nt window in the 74-nt references (Monte-Carlo p, never 0) | check, computed on the real reference files (C-60) |
| `track_a_authors_filter.py` | applies the authors' own read filter (notebook cells 1-2) to the processed FASTA files and prints reads, kept reads, perfect reads and fractions, next to the prediction registered in C-70 | tool for the maintainer's machine; tested on synthetic data only, not yet run on the real archive |
| `extra_nt_profile.py` | descriptive profile of the 9 to 13 nucleotides outside the 74-nt span of the reads that the authors' filter keeps (length distribution, distinct strings, most common strings, per-position composition, label by a rule registered in C-76); no model; read-only on the zip |
| `dc_baseline.py` | D_C falsifier baseline for the toy (bootstrap interval over seeds) | toy model |
| `qt45_fastq_plan.md` | how to produce the input for the tool from the public QT45 data | plan |
| `bootstrap_calibration.py`, `calibration_runs.md` | simulation check of the family-aware parametric bootstrap and its recorded outputs | run, simulation only |
| `results/` | outputs of gate 2: `DATA_INVENTORY_DRAFT_run1.md` (raw script output of run 1, unchanged), `DATA_INVENTORY.md` (reviewed), `PREREG.md` (draft v0.5 of the Track B pre-registration, round 20; v0.1 to v0.4 superseded), `D_NULL_CALIBRATION_v05.md` (pilot calibration of D against its null, synthetic data), `SUPPLEMENT_NOTES.md` (what the Supplementary Materials say about library preparation, barcodes, Q30 and UMI, with page numbers), `TRACK_A_RESULT_run1.md` and `EXTRA_NT_RESULT_run1.md` (raw outputs of the maintainer's Track A and extra-nucleotide runs, unchanged) | stage A done, B and C not started |
| `stage_a_inventory.py` | stage A of gate 2 as one command on a downloaded zip; writes DATA_INVENTORY_DRAFT.md | tested on synthetic zips only |
| `gate2_agent_prompt.md` | human steps, guardrails and the prompt for whoever runs gate 2 with network access | not executed |

`legacy/check_round2_original.py` is the superseded round-2 script (flawed Price toy, see `ledger/corrections.yaml` X-11), kept only to reproduce the numbers in the Persian supplement.

Nothing here has been fitted to real QT45 sequencing reads (only the reference-window scan has used real files, C-60). Do not cite any output as a QT45 result until `qt45_error_models.py` has been run on it.
