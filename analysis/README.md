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
| `qt45_error_models.py` | compares independent / triplet-cluster / heterogeneity error models on read-level counts | tool, validated on synthetic data only |
| `qt45_fastq_plan.md` | how to produce the input for the tool from the public QT45 data | plan |

`legacy/check_round2_original.py` is the superseded round-2 script (flawed Price toy, see `ledger/corrections.yaml` X-11), kept only to reproduce the numbers in the Persian supplement.

Nothing here has been run on real QT45 sequencing data. Do not cite any output as a QT45 result until `qt45_error_models.py` has been run on it.
