# Figures

Four figures made from the numbers in this repository. Nothing is drawn by hand and nothing needs a network:
`python3 -m analysis.make_figures` regenerates all four from `ledger/*.yaml`, `analysis/results/`, `rounds/raw/` and
`analysis/eigen_threshold.py` (needs matplotlib, listed in `requirements.txt`). A test (`tests/test_numbers.py`) runs the
script into a temporary folder on every push.

Every figure states its own status in its title: simulated data is labelled as simulated. No figure shows a real QT45
read, because no real read has been analysed yet (see [`PROJECT_STATE.md`](../PROJECT_STATE.md)).

| File | What it shows | Source of the numbers |
|---|---|---|
| `fig1_d_against_null.png` | The statistic D against its own refit null on synthetic data: one dot per data set. Left: 50,000 reads, nine matrices per setting, independent errors at rate 0.02 and 0.05 against a parity-type pattern with the **same marginal rate** (and the original generator, marginal rate 0.0775). Right: GPT's 500,000-read runs. The parity ratio exceeds the independent one only at the higher rate; at 0.02 the ranges overlap. No margin is set (C-123, C-125, C-127). | ledger C-118, C-119, C-123, C-127; `analysis/results/matched_design_*.csv`, `rounds/raw/round21_gpt_scale_run/` |
| `fig2_ledger_growth.png` | Claims and corrections in the ledger by the round recorded on each entry (for a claim, the round that set its current status, `ledger/SCHEMA.md`). A correction names who made the earlier error. | `ledger/claims.yaml`, `ledger/corrections.yaml` |
| `fig3_qt45_windows.png` | The 74-nt QT45 reference, the 45-nt window and the triplet frames used by the read-level statistics, to scale: 15 triplets for the (−) strand; 7 triplets, a hexamer and 6 triplets for the (+) strand. | ledger C-62, C-77, C-106; the reference files of the Zenodo archive (read in place by `analysis/stage_a_inventory.py`) |
| `fig4_eigen_threshold.png` | The exact single-peak Eigen threshold sigma_min = q^(−L) for a 45-nt template under independent errors (a model, not an observation) against the per-nucleotide fidelity q, with the paper's q = 0.941 marked (sigma_min = 15.43) and two dashed lines at 1/Q from the measured perfect-copy fractions (10.9 % for the (−) step, 43.4 % for the (+) step). Whether a complete cycle crosses the threshold cannot be decided with current data. | `analysis/eigen_threshold.py`; ledger C-05 |

`social_preview.png` (1280 x 640 px, under 100 KB) is the card for the repository's social preview. GitHub offers no way to set it
from a script: upload it by hand under *Settings, General, Social preview*. It is drawn by the same script (`social_preview()`).

## Alt text

- **fig1:** two-panel dot plot of D divided by its null mean for synthetic data sets. Left panel, 50,000 reads: independent errors at rates 0.02 and 0.05 lie between about 0.84 and 1.15 around the value 1; parity matched to 0.02 lies between 0.95 and 1.23, matched to 0.05 between 1.04 and 1.36, the original generator between 1.10 and 1.32. Right panel, 500,000 reads: independent errors at three rates between 0.88 and 1.13 and one parity matrix at 1.19.
- **fig2:** step lines of cumulative claims and corrections against round number, both rising with each round.
- **fig3:** to-scale strip of the 74-nt reference with the 16-nt left primer, the 45-nt window and the 13-nt right primer; below it the triplet frames of both strands as numbered cells.
- **social_preview:** the title "chemistry-to-life", the subtitle "Evidence ledger and tested calculations: from the origin of life to cooperation", a row of 13 blue cells with one orange double cell for the hexamer, and the note "Not peer reviewed. Agreement between two AI analysts is not verification."
- **fig4:** falling log-scale curve (about 115 at 90 percent, 1.25 at 99.5 percent) of the minimum selective advantage against per-nucleotide fidelity (90 to 99.6 percent) for a 45-nt template, with a marked point at 94.1 percent and two horizontal dashed lines at 9.17 and 2.30.

## Licence and provenance

The figures are original work of this repository (CC BY 4.0, see [`../CONTENT_LICENSE.md`](../CONTENT_LICENSE.md)). The paper's own
figures are not copied here for copyright reasons; figure 3 is redrawn from the reference sequences, not from the paper's image.
