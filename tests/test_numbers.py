import math
from pathlib import Path

import numpy as np
import pytest
from analysis import eigen_threshold as E, poisson_loading as P, triplet_cluster_fit as T, price_check as PC
from analysis import multilevel_sim as M, qt45_error_models as Q
from analysis import qt45_sequence_check as SC, dc_baseline as DC


def test_eigen_exact_values():
    assert E.sigma_min_independent(0.941, 45) == pytest.approx(15.43, abs=0.01)
    assert E.sigma_min_exp_approx(0.941, 45) == pytest.approx(14.22, abs=0.01)  # approximation underestimates
    got = [E.l_max(0.941, s) for s in (2, 5, 10, 100)]
    assert got == pytest.approx([11.4, 26.5, 37.9, 75.7], abs=0.05)


def test_eigen_from_measured_perfect_fraction():
    assert E.sigma_min_from_perfect_fraction(0.109) == pytest.approx(9.17, abs=0.01)
    assert E.sigma_min_from_perfect_fraction(0.434) == pytest.approx(2.30, abs=0.01)
    assert 1 / (0.109 * 0.434) == pytest.approx(21.1, abs=0.05)


def test_poisson_numbers():
    assert P.mean_copies(8e-9, 1e-6) == pytest.approx(2.523, abs=0.002)
    assert P.p_empty(8e-9, 100e-9) == pytest.approx(0.9975, abs=1e-4)
    assert P.p_empty(8e-9, 200e-9) == pytest.approx(0.980, abs=1e-3)
    assert P.p_empty(80e-9, 200e-9) == pytest.approx(0.817, abs=1e-3)
    assert P.p_some_daughter_empty_symmetric(5) == pytest.approx(0.0625)


def test_triplet_cluster_numbers():
    m = T.fit_m(0.941, 0.109, 15)
    assert m == pytest.approx(1.289, abs=0.002)
    assert T.independent_perfect(0.941) == pytest.approx(0.065, abs=0.001)
    assert T.nt_fidelity_from_m(m, 0.434, 15) == pytest.approx(0.9768, abs=0.0005)
    assert T.mixture_perfect(0.98, 0.90) == pytest.approx(0.2058, abs=0.0005)


def test_price_identity_closes_and_equal_weights_do_not():
    r = PC.run()
    assert abs(r["identity_gap"]) < 1e-12
    assert abs(r["between_equal_weight"] - r["between"]) > 1e-3  # unequal sizes: equal weights break it


def test_multilevel_identity_and_determinism():
    a = M.simulate(N0=5, s=0.9, seed=3, cycles=40)
    b = M.simulate(N0=5, s=0.9, seed=3, cycles=40)
    assert [x["p"] for x in a] == [x["p"] for x in b]
    assert max(abs(x["gap"]) for x in a) < 1e-12
    assert all(x["within"] <= 1e-12 for x in a)  # parasites always gain inside compartments


def test_composition_memory_effect_in_toy():
    # same bottleneck N0=10: memory (s=0) keeps cooperators, full pooling (s=1) loses them
    keep = M.summarise(M.simulate(N0=10, s=0.0, seed=1))["p_mean"]
    lose = M.summarise(M.simulate(N0=10, s=1.0, seed=1))["p_mean"]
    assert keep > 0.9 and lose < 0.1


def test_heritability_of_composition_tracks_one_minus_s():
    for s in (0.0, 0.5, 0.9):
        rows = M.simulate(N0=5, s=s, seed=2, cycles=200)
        h = np.nanmean([x["h_comp"] for x in rows if x["t"] >= 100])
        assert h == pytest.approx(1 - s, abs=0.1)


@pytest.mark.parametrize("name,gen", [("ind", Q.sim_ind), ("clu", Q.sim_clu), ("het", Q.sim_het)])
def test_error_model_recovers_generator(name, gen):
    rng = np.random.default_rng(11)
    res = Q.compare(gen(rng, 20000))
    assert res["best_bic"] == name


def test_cluster_fit_recovers_m():
    rng = np.random.default_rng(5)
    res = Q.compare(Q.sim_clu(rng, 50000, tau=0.137, pi=(0.8, 0.18, 0.02)))
    clu = [f for f in res["fits"] if f["model"] == "clu"][0]
    assert clu["params"]["m"] == pytest.approx(0.8 + 0.36 + 0.06, abs=0.02)


def test_one_step_sign_rule_exact():
    """tau=1, mu=0, equal compartment sizes: dp*w_bar = beta*Var_k(p) - cost*p(1-p), i.e. sign = sign(beta*r - cost)."""
    beta, cost = 1.0, 0.2
    rows = M.simulate(N0=5, s=1.0, beta=beta, cost=cost, tau=1, mu=0.0, cycles=30, seed=4)
    for x in rows:
        p, r = x["p"], x["r"]
        if not (0 < p < 1):
            continue
        lhs = x["between"] + x["within"]
        rhs = (beta * r - cost) * p * (1 - p) / (1 + (beta - cost) * p)
        assert lhs == pytest.approx(rhs, abs=1e-12)


# ---- round 4 additions ----
def test_cluhet_recovered_and_beats_simpler_models():
    rng = np.random.default_rng(3)
    res = Q.compare(Q.sim_cluhet(rng, 20000))
    assert res["best_bic"] == "cluhet"
    ch = [f for f in res["fits"] if f["model"] == "cluhet"][0]["params"]
    assert ch["mean_tau"] == pytest.approx(3 / 18, abs=0.01)
    assert ch["m"] == pytest.approx(0.8 + 0.36 + 0.06, abs=0.02)


def test_bootstrap_interval_for_m_covers_truth_and_group_resampling_is_wider_for_duplicates():
    rng = np.random.default_rng(5)
    X = Q.sim_clu(rng, 6000, tau=0.137, pi=(0.8, 0.18, 0.02))
    true_m = 0.8 + 0.36 + 0.06
    r = Q.bootstrap_m(X, B=400)
    assert r["lo"] < true_m < r["hi"]
    # PCR duplicates: 300 molecules, each read 20 times. Resampling reads pretends there are 6000
    # independent molecules; resampling families (groups) gives the honest, wider interval.
    D = np.repeat(X[:300], 20, axis=0)
    groups = np.repeat(np.arange(300), 20)
    naive = Q.bootstrap_m(D, B=400)
    honest = Q.bootstrap_m(D, B=400, groups=groups)
    assert (honest["hi"] - honest["lo"]) > 2 * (naive["hi"] - naive["lo"])


def test_cross_validation_agrees_with_generator():
    rng = np.random.default_rng(8)
    assert Q.cross_validate(Q.sim_clu(rng, 8000))["best"] == "clu"
    assert Q.cross_validate(Q.sim_het(rng, 8000))["best"] == "het"


def test_parametric_bootstrap_separates_true_and_false_extra_structure():
    rng = np.random.default_rng(4)
    null_data = Q.sim_clu(rng, 4000)
    assert Q.parametric_delta_bic(null_data, null="clu", alt="cluhet", B=20, seed=1)["p"] > 0.05
    alt_data = Q.sim_cluhet(rng, 4000)
    assert Q.parametric_delta_bic(alt_data, null="clu", alt="cluhet", B=20, seed=1)["p"] < 0.05


def test_gpt_round4_sequence_is_unsupported_by_the_papers_named_base_pairs():
    seq = SC.GPT_ROUND4_PLUS
    assert len(seq) == 45 and SC.tiles(seq, SC.GPT_ROUND4_BLOCKS)       # tiling is true but circular
    assert SC.identity_matches(seq) <= 3                                 # chance level is about 3.5 of 14
    rep = SC.report(seq, n_null=300, seed=2)
    assert rep["best_alignment"][0] <= rep["null_q95"] + 1               # no alignment beats chance


def test_sequence_check_accepts_a_sequence_built_to_satisfy_the_text():
    seq = ["A"] * 45
    for p, b in SC.PAPER_CONSTRAINTS.items():
        seq[p - 1] = b
    assert SC.identity_matches("".join(seq)) == len(SC.PAPER_CONSTRAINTS) == 14
    assert SC.best_alignment("".join(seq))[0] == 14


def test_reproduction_step_adds_no_systematic_mean_change_for_any_s():
    """Daughters are drawn from yield-weighted parents, so E[p_daughter] = p_after for every s:
    composition memory changes the variance among compartments, not the mean response (this is why
    h_comp x beta_C is not the response of the mean in the toy)."""
    for s in (0.0, 1.0):
        d = []
        for sd in range(1, 7):
            d += [x["drift"] for x in M.simulate(N0=5, s=s, seed=sd, cycles=60) if 0 < x["p"] < 1]
        d = np.array(d)
        assert abs(d.mean()) < 4 * d.std(ddof=1) / np.sqrt(len(d))


def test_dc_baseline_pattern():
    import warnings
    warnings.filterwarnings("ignore")
    d2 = DC.dc_table(N0s=(2,), seeds=range(1, 5), B=200)[0]
    d10 = DC.dc_table(N0s=(10,), seeds=range(1, 5), B=200)[0]
    assert abs(d2["D_C"]) < 0.01          # cooperators fix at every s: the criterion cannot reject the toy here
    assert d10["lo"] > 0.9                # strong, positive D_C


def test_hexamer_site_ends_are_consistent_for_one_site_only():
    r = SC.site_report(SC.GPT_ROUND4_PLUS)
    assert r["(-)"]["22-27"] is True                 # AUCAAU = reverse complement of pppAUUGAU
    assert not any(v for k, v in r["(+)"].items())
    assert r["(-)"]["25-30"] is False                # G25-C30 is satisfied by neither strand


def test_random_mixing_null_has_between_compartment_variance_one_over_N0():
    """GPT's M_RNA0 null (round 5): with random mixing (s = 1) and binomial loading of N0 molecules,
    V_C = p(1-p)/N0, so r = 1/N0. Checked in the toy (mean over cycles with 0 < p < 1)."""
    import warnings
    warnings.filterwarnings("ignore")
    for N0 in (2, 5):
        rs = []
        for sd in range(1, 4):
            rs += [x["r"] for x in M.simulate(N0=N0, s=1.0, seed=sd, cycles=60)
                   if x["t"] >= 10 and np.isfinite(x["r"])]
        assert np.mean(rs) == pytest.approx(1.0 / N0, rel=0.05)


def test_parametric_bootstrap_families_is_more_conservative_with_duplicates():
    # 150 independent molecules from the independent model, each read 10 times (PCR duplicates).
    # Treating the 1500 reads as independent inflates the evidence for a richer model; telling the
    # bootstrap about the families must widen the null distribution (worst case: identical copies).
    rng = np.random.default_rng(5)
    mols = Q.sim_ind(rng, 150)
    dup = np.repeat(mols, 10, axis=0)
    fam = np.repeat(np.arange(150), 10)
    naive = Q.parametric_delta_bic(dup, null="ind", alt="clu", B=60, seed=2)
    aware = Q.parametric_delta_bic(dup, null="ind", alt="clu", B=60, seed=2, families=fam)
    assert naive["observed"] == pytest.approx(aware["observed"])
    assert aware["null_q95"] > 2 * max(naive["null_q95"], 1.0)
    assert aware["p"] >= naive["p"]
    assert aware["B"] == 60 and 0 < aware["p_mc"] <= 1
    # without families the old behaviour is unchanged
    again = Q.parametric_delta_bic(dup, null="ind", alt="clu", B=60, seed=2)
    assert again["p"] == naive["p"] and again["null_mean"] == naive["null_mean"]
    with pytest.raises(ValueError):
        Q.parametric_delta_bic(dup, null="ind", alt="clu", B=5, families=fam[:-1])


def _dup_data(rng, G, gen, noise=0.0):
    mols = gen(rng, G)
    sizes = rng.geometric(0.2, size=G)  # variable family sizes, mean 5
    fam = np.repeat(np.arange(G), sizes)
    X = np.repeat(mols, sizes, axis=0).copy()
    if noise > 0:  # near-copies: extra independent single-triplet errors in some reads
        hit = np.where(rng.random(len(X)) < noise)[0]
        pos = rng.integers(0, X.shape[1], size=len(X))
        for i in hit:
            X[i, pos[i]] = min(3, X[i, pos[i]] + 1)
    return X, fam


def test_family_aware_bootstrap_regression_guard():
    # REGRESSION GUARD, not a calibration proof: 30 null datasets (variable family sizes, exact and
    # near-identical copies) and 10 power datasets, B = 40, fixed seeds, a coarse bound of 20% on
    # the rejection rate at nominal 5%. The real calibration (K = 200, B = 199, with intervals) is
    # analysis/bootstrap_calibration.py; its recorded output is in analysis/calibration_runs.md.
    for noise in (0.0, 0.2):
        rng = np.random.default_rng(11)
        naive, aware = [], []
        for k in range(30):
            X, fam = _dup_data(rng, 120, Q.sim_ind, noise)
            naive.append(Q.parametric_delta_bic(X, "ind", "clu", B=40, seed=k)["p_mc"] < 0.05)
            aware.append(Q.parametric_delta_bic(X, "ind", "clu", B=40, seed=k, families=fam)["p_mc"] < 0.05)
        assert np.mean(naive) > 0.25
        assert np.mean(aware) <= 0.20
    rng = np.random.default_rng(21)
    hits = []
    for k in range(10):
        X, fam = _dup_data(rng, 400, lambda r, n: Q.sim_clu(r, n, tau=0.137))
        hits.append(Q.parametric_delta_bic(X, "ind", "clu", B=40, seed=k, families=fam)["p_mc"] < 0.05)
    assert np.mean(hits) >= 0.8


def test_molecule_level_estimand_helpers():
    rng = np.random.default_rng(8)
    G = 200
    mols = Q.sim_clu(rng, G, tau=0.137)
    sizes = rng.geometric(0.2, size=G)
    sizes[:20] = 60  # a few heavily amplified families
    fam = np.repeat(np.arange(G), sizes)
    X = np.repeat(mols, sizes, axis=0)
    # collapse: one read per family, deterministic for a seed
    C, keep = Q.collapse_families(X, fam, seed=3)
    assert C.shape[0] == G and len(set(fam[keep])) == G
    assert np.array_equal(C, Q.collapse_families(X, fam, seed=3)[0])
    # molecule-weighted m equals the m of the unique molecules when copies are identical;
    # read-weighted m is pulled towards the amplified families
    bm = Q.bootstrap_m(X, B=200, seed=1, groups=fam, weighting="molecules")
    br = Q.bootstrap_m(X, B=200, seed=1, groups=fam, weighting="reads")
    m_mol = Q.bootstrap_m(mols, B=10, seed=1)["m"]
    assert bm["m"] == pytest.approx(m_mol) and bm["weighting"] == "molecules"
    assert br["m"] != pytest.approx(m_mol, abs=1e-6)
    with pytest.raises(ValueError):
        Q.bootstrap_m(X, B=5, groups=fam, weighting="nonsense")
    # cross_validate: the group-aware SE is much larger than the naive one on duplicated data
    two = ("ind", "clu")
    cv_naive = Q.cross_validate(X, k=5, seed=0, models=two)
    cv_grp = Q.cross_validate(X, k=5, seed=0, groups=fam, models=two)
    assert cv_naive["best"] == cv_grp["best"] == "clu"
    assert cv_grp["models"]["ind"]["se"] > 3 * cv_naive["models"]["ind"]["se"]


def test_guards_family_ids_and_collapse_sensitivity():
    rng = np.random.default_rng(4)
    X = Q.sim_clu(rng, 300, tau=0.137)
    # a single group cannot be resampled; fewer groups than folds is not estimable
    with pytest.raises(ValueError):
        Q.bootstrap_m(X, B=5, groups=np.zeros(300, dtype=int))
    with pytest.raises(ValueError):
        Q.cross_validate(X, k=5, groups=np.repeat([0, 1, 2], 100))
    assert Q.bootstrap_m(X, B=20, seed=0)["n_units"] == 300  # independent rows: resample reads
    # (replicate, UMI) ids: the same UMI in two libraries must not merge
    fam = Q.make_family_ids(["r1", "r1", "r2", "r2"], ["AAA", "AAA", "AAA", "CCC"])
    assert fam[0] == fam[1] and fam[2] != fam[0] and fam[2] != fam[3] and len(set(fam)) == 3
    # seed sensitivity of the one-read-per-family matrix: small spread of m and the same winner
    sizes = rng.geometric(0.25, size=300)
    famid = np.repeat(np.arange(300), sizes)
    Xd = np.repeat(X, sizes, axis=0)
    rows = Q.collapse_sensitivity(Xd, famid, seeds=range(8), null="ind", alt="clu")
    ms = np.array([r["m"] for r in rows])
    assert len(rows) == 8 and ms.std() < 0.08 and {r["best_bic"] for r in rows} <= {"clu", "cluhet"}


def test_stage_a_inventory_on_synthetic_zip(tmp_path):
    import json
    import zipfile
    from analysis import stage_a_inventory as S
    zp = tmp_path / "fake.zip"
    nb = {"cells": [{"cell_type": "code", "source": ["import os\n", "os.system('echo SHOULD_NOT_RUN')\n"]},
                    {"cell_type": "markdown", "source": ["text"]}]}
    with zipfile.ZipFile(zp, "w") as z:
        z.writestr("a/QT45plusref.fasta", ">ref\nGCCCCCGAGAUCGGAAACAUUGAUGACUCGCAGGCGGCAAGGGGC\n")
        z.writestr("a/processed_self/reads.fasta", "".join(f">read{i}\n{'ACGU' * (10 + i % 3)}\n" for i in range(50)))
        z.writestr("a/nb.ipynb", json.dumps(nb))
        z.writestr("../evil.txt", "x")
    out = tmp_path / "out"
    S.main([str(zp), "--count", "--out", str(out)])
    text = (out / "DATA_INVENTORY_DRAFT.md").read_text(encoding="utf-8")
    assert "DIFFERS FROM" in text                       # md5 of the fake zip is not the expected one
    assert "SUSPICIOUS NAME" in text                    # hostile member flagged, never extracted
    assert not (tmp_path / "evil.txt").exists()
    assert "records: 50" in text and "length min/median/max" in text
    assert "GCCCCCGAGAUCGGAAACAUUGAUGACUCGCAGGCGGCAAGGGGC" in text and "best window" in text
    assert "NOT DETERMINED" in text and "UMI" in text
    code = (out / "notebooks" / "nb.ipynb.code.txt").read_text(encoding="utf-8")
    assert "os.system" in code                          # copied as text only, not executed
    assert not any(p.name == "SHOULD_NOT_RUN" for p in tmp_path.iterdir())


def test_stage_a_inventory_friendly_errors(tmp_path):
    from analysis import stage_a_inventory as S
    for arg, needle in ((str(tmp_path / "nope.zip"), "file not found"), (str(tmp_path), "is a folder")):
        with pytest.raises(SystemExit) as e:
            S.main([arg, "--out", str(tmp_path / "o")])
        assert needle in str(e.value)
    bad = tmp_path / "bad.zip"
    bad.write_bytes(b"not a zip")
    with pytest.raises(SystemExit) as e:
        S.main([str(bad), "--out", str(tmp_path / "o")])
    assert "not a readable zip" in str(e.value)


# Real reference sequences from the Zenodo archive fidelity_zenodo.zip (10.5281/zenodo.13891380, MIT licence),
# files QT45plusref.fasta / QT45minusref.fasta, as listed by analysis/stage_a_inventory.py (round 11).
REF_PLUS = "GGGCUGCCAACCGGGCAGGGCAGCGCAGUCGGACAUUGAUAACGGAAUCGAGCCCGCCGGGUCGGCAUGGCAUC"
REF_MINUS = "GGGCUGCCAACCGGGGCGGGCUCGAUUCCGUUAUCAAUGUCCGACUGCGCUGCCCUGCGGGUCGGCAUGGCAUC"
REF_HH = "GGAUUCACUGCGAUAGAGUCCUGCCAACCGGCUCGACUGAUGAGGCGCGGGUCGGCAUGGCAUC"
GPT_TRIPLETS = {"GCC", "CCC", "GAG", "AUC", "GGA", "AAC", "GAC", "UCG", "CAG", "GCG", "GCA", "AGG", "GGC"}


def test_real_reference_window_matches_paper_identities_and_triplets():
    from analysis import qt45_sequence_check as SC
    assert len(REF_PLUS) == len(REF_MINUS) == 74
    rp = SC.scan_windows(REF_PLUS, n_null=300, seed=0)
    assert rp["best"] == (14, "as given", 13) and rp["runner_up"] <= 8 and rp["p_null"] == 0.0
    assert rp["p_mc"] == pytest.approx(1 / 301) and rp["n_null"] == 300  # never reported as p = 0
    assert rp["window"] == "GGCAGGGCAGCGCAGUCGGACAUUGAUAACGGAAUCGAGCCCGCC"
    rm = SC.scan_windows(REF_MINUS, n_null=300, seed=0)
    assert rm["best"][0] == 14 and rm["best"][1] == "revcomp" and rm["runner_up"] <= 8
    # the minus-reference window (read on its reverse-complement strand) equals the plus window at
    # positions 2-45; position 1 differs (C versus G) and is not constrained by the paper identities
    assert rm["window"][1:] == rp["window"][1:] and rm["window"][0] != rp["window"][0]
    # a hammerhead reference is not a QT45 reference
    assert SC.scan_windows(REF_HH, n_null=300, seed=0)["best"][0] < 12
    before, hexamer, after = SC.tile_window(rp["window"])
    assert hexamer == "AUUGAU" and len(before) == 7 and len(after) == 6
    triplets = before + after
    assert len(set(triplets)) == 13 and set(triplets) == GPT_TRIPLETS
    # GPT's block order (round 4) is the reverse of the 5'->3' tiling; its concatenation is not the sequence
    gpt_blocks = ["GCC", "CCC", "GAG", "AUC", "GGA", "AAC", "AUUGAU", "GAC", "UCG", "CAG", "GCG", "GCA", "AGG", "GGC"]
    assert "".join(reversed(gpt_blocks)) == rp["window"]
    assert "".join(gpt_blocks) == SC.GPT_ROUND4_PLUS and SC.GPT_ROUND4_PLUS != rp["window"]


def test_position_models_are_consistent_and_nested():
    rng = np.random.default_rng(5)
    X = Q.sim_clu_pos(rng, 4000)
    for name in ("ind_pos", "clu_pos"):
        fit = Q.FITTERS[name](X)
        assert Q.read_loglik(fit, X).sum() == pytest.approx(fit["ll"], rel=1e-9)  # fitter and per-read likelihood agree
    assert Q.fit_ind_pos(X)["ll"] >= Q.fit_ind(X)["ll"] - 1e-6   # ind is nested in ind_pos
    assert Q.fit_clu_pos(X)["ll"] >= Q.fit_clu(X)["ll"] - 1e-6   # clu is nested in clu_pos
    fit = Q.fit_ind_pos(Q.sim_ind_pos(rng, 60000))
    assert fit["params"]["e"] == pytest.approx(np.linspace(0.01, 0.15, 15), abs=0.004)  # generator recovered
    sim = Q.simulate_from(Q.fit_clu_pos(X), 60000, 15, np.random.default_rng(1))
    assert Q.fit_clu_pos(sim)["params"]["tau"] == pytest.approx(Q.fit_clu_pos(X)["params"]["tau"], abs=0.02)


def test_position_effects_alone_fake_clustering_unless_position_is_modelled():
    rng = np.random.default_rng(3)
    X = Q.sim_ind_pos(rng, 6000)                      # independent errors, hard and easy positions
    assert Q.compare(X)["best_bic"] in ("clu", "cluhet")                    # the four pooled models are fooled
    assert Q.compare(X, models=Q.ALL_MODELS)["best_bic"] == "ind_pos"       # the position-aware set is not
    assert Q.parametric_delta_bic(X, "ind", "clu", B=39, seed=1)["p_mc"] <= 0.05          # false 'clustering'
    assert Q.parametric_delta_bic(X, "ind_pos", "clu_pos", B=39, seed=1)["p_mc"] > 0.05  # no clustering beyond position
    Y = Q.sim_clu_pos(rng, 6000)                      # real clustering on top of position effects
    assert Q.compare(Y, models=Q.ALL_MODELS)["best_bic"] == "clu_pos"
    assert Q.parametric_delta_bic(Y, "ind_pos", "clu_pos", B=39, seed=1)["p_mc"] <= 0.05


def test_track_a_constants_are_the_notebooks_and_equal_the_reference_files():
    from analysis import track_a_authors_filter as TA
    assert TA.CORRECT["plus"] == REF_PLUS.replace("U", "T") and TA.CORRECT["minus"] == REF_MINUS.replace("U", "T")
    r = TA.rc_dna(TA.CORRECT["plus"])
    assert r.index(TA.LEFT) == 0 and r.index(TA.RIGHT) + len(TA.RIGHT) == 74     # the filter cuts exactly the whole 74 nt
    assert TA.authors_filter("ACGTACGTAC" + r + "TTGCA") == TA.CORRECT["plus"]
    # the analysis window of the notebook, [13:-16], is the window found independently from the paper's identities (C-60)
    w = TA.CORRECT["plus"][13:-16]
    assert len(w) == 45 and SC.scan_windows(REF_PLUS, n_null=20)["window"].replace("U", "T") == w
    # the (-) window of the same slice is NOT the reverse complement of the (+) window: it is shifted by one nucleotide (C-69)
    wm = TA.CORRECT["minus"][13:-16]
    assert wm != TA.rc_dna(w) and wm == "G" + TA.rc_dna(w)[:-1]


def test_track_a_on_synthetic_zip_and_friendly_errors(tmp_path):
    import zipfile
    from analysis import track_a_authors_filter as TA
    rcm, rcp = TA.rc_dna(TA.CORRECT["minus"]), TA.rc_dna(TA.CORRECT["plus"])

    def mut(s, i):
        return s[:i] + ("A" if s[i] != "A" else "C") + s[i + 1:]

    flank = lambda s: "ACGTACGTAC" + s + "TTGCA"
    minus = ([flank(rcm)] * 5 + [flank(mut(rcm, 30))] * 3 + [flank(mut(rcm, 3))] * 2          # 5 perfect, 3 window errors, 2 primer errors
             + [flank(rcm[:40] + "G" + rcm[40:])] * 2 + [flank(rcm[:40] + rcm[41:])]            # insertion, deletion: length != 74
             + [TA.CORRECT["minus"]])                                                            # wrong orientation
    plus = [flank(rcp)] * 4 + [flank(mut(rcp, 30))] * 4
    zp = tmp_path / "fake.zip"
    with zipfile.ZipFile(zp, "w") as z:
        z.writestr("a/self_analysis_zenodo/QT45minusref.fasta", ">m\n" + TA.CORRECT["minus"].replace("T", "U") + "\n")
        z.writestr("a/self_analysis_zenodo/QT45plusref.fasta", ">p\n" + TA.CORRECT["plus"] + "\n")
        z.writestr("a/self_analysis_zenodo/processed_self/QTminusbyQT_NNN.fasta", "".join(f">r{i}\n{s}\n" for i, s in enumerate(minus)))
        z.writestr("a/self_analysis_zenodo/processed_self/QTplusbyQT_defhex.fasta", "".join(f">r{i}\n{s}\n" for i, s in enumerate(plus)))
        z.writestr("a/self_analysis_zenodo/processed_self/QTplusby5TU_def.fasta", ">x\nACGT\n")
        z.writestr("__MACOSX/a/self_analysis_zenodo/processed_self/._QTminusbyQT_def.fasta", "junk")
        z.writestr("../evil.fasta", ">e\nACGT\n")
    out = tmp_path / "out"
    TA.main([str(zp), "--out", str(out)])
    text = (out / "TRACK_A_DRAFT.md").read_text(encoding="utf-8")
    # 14 reads: 5 perfect + 3 window errors are kept (8); a primer error, an insertion, a deletion and a wrong orientation are dropped
    assert "| `QTminusbyQT_NNN` | minus | 14 | 8 | 0.5714 | 5 | 0.6250 |" in text
    assert "| `QTplusbyQT_defhex` | plus | 8 | 8 | 1.0000 | 4 | 0.5000 |" in text
    assert "minus True, plus True" in text and "NO |" in text                              # prediction not met by the fake data
    assert "QTminusby5TU_NNN" in text and "NOT found" in text                               # missing expected files are listed
    assert not (tmp_path / "evil.fasta").exists()
    with pytest.raises(SystemExit):
        TA.main([str(tmp_path / "nope.zip")])
    with pytest.raises(SystemExit):
        TA.main([str(tmp_path)])


def test_extra_nt_profile_labels_and_synthetic_zip(tmp_path):
    import random
    import zipfile
    from collections import Counter
    from analysis import extra_nt_profile as E
    from analysis import track_a_authors_filter as TA
    core = TA.rc_dna(TA.CORRECT["plus"])
    assert E.split_read("ACGT" + core + "TTTTT") == ("ACGT", "TTTTT")
    assert E.split_read("ACGT" + core[:-1] + "TT") is None                       # span != 74: the authors' filter drops it
    rng = random.Random(1)
    few = Counter({"ACGTAC": 1000, "GGGTTT": 900})
    assert E.label(few).startswith("few distinct")
    uni = Counter("".join(rng.choice("ACGT") for _ in range(8)) for _ in range(30000))
    assert E.label(uni).startswith("diverse and near-uniform")
    skew = Counter("".join(rng.choice("AC") for _ in range(8)) for _ in range(30000))
    assert E.label(skew).startswith("undetermined")                              # 256 distinct, two bases only
    # synthetic zip: file A has a constant 5' index and random 6-nt 3' tags; file B has no extras
    pre, tags = "ACGTAC", ["".join(rng.choice("ACGT") for _ in range(6)) for _ in range(40)]
    a = [pre + core + t for t in tags]
    b = [core] * 5
    zp = tmp_path / "fake.zip"
    with zipfile.ZipFile(zp, "w") as z:
        z.writestr("x/self_analysis_zenodo/processed_self/QTminusbyQT_NNN.fasta", "".join(f">r{i}\n{s}\n" for i, s in enumerate(a)))
        z.writestr("x/self_analysis_zenodo/processed_self/QTplusbyQT_defhex.fasta", "".join(f">r{i}\n{s}\n" for i, s in enumerate(b)))
        z.writestr("__MACOSX/x/self_analysis_zenodo/processed_self/._QTminusbyQT_def.fasta", "junk")
    out = tmp_path / "out"
    E.main([str(zp), "--out", str(out)])
    text = (out / "EXTRA_NT_DRAFT.md").read_text(encoding="utf-8")
    assert "`QTminusbyQT_NNN` (minus), kept reads 40" in text and "ACGTAC" in text
    assert "few distinct (index or barcode-like): 1 distinct at modal length 6" in text          # 5' constant
    assert "no extra nucleotides" in text                                                        # file B has none
    assert "NOT found" in text
    with pytest.raises(SystemExit):
        E.main([str(tmp_path / "nope.zip")])
    with pytest.raises(SystemExit):
        E.main([str(tmp_path)])


def test_figure4_reading_matches_the_references():
    """Fig. 4C and 4D of the QT45 paper as read by eye from a screenshot (GPT and Claude independently, round 15, C-77, C-80):
    the printed products and the substrate lists must reproduce the notebook window [13:58] of the reference files."""
    from analysis import track_a_authors_filter as TA
    tr = lambda s: s.replace("U", "T")
    minus_d = "GGG CGG GCU CGA UUC CGU UAU CAA UGU CCG ACU GCG CUG CCC UGC".split()                       # panel D, (-), 5' to 3'
    minus_c_top_to_bottom = "UGC CCC CUG GCG ACU CCG UGU CAA UAU CGU UUC CGA GCU CGG GGG".split()          # panel C, (-), 15 substrates
    plus_d = "GGC AGG GCA GCG CAG UCG GAC AUUGAU AAC GGA AUC GAG CCC GCC".split()                           # panel D, (+), hexamer in one block
    plus_c_top_to_bottom = "GCC CCC GAG AUC GGA AAC AUUGAU GAC UCG CAG GCG GCA AGG GGC".split()            # panel C, (+), 14 substrates
    assert len(minus_d) == 15 and len(minus_c_top_to_bottom) == 15 and len(plus_d) == 14 and len(plus_c_top_to_bottom) == 14
    assert minus_c_top_to_bottom[::-1] == minus_d and plus_c_top_to_bottom[::-1] == plus_d                  # read in the order of synthesis
    assert tr("".join(minus_d)) == TA.CORRECT["minus"][13:58]                                               # candidate A of C-77
    assert tr("".join(plus_d)) == TA.CORRECT["plus"][13:58]
    assert "".join(plus_d).index("AUUGAU") + 1 == 22                                                         # hexamer at window positions 22 to 27
    assert tr("CUGCCAACCG") == TA.CORRECT["minus"][3:13] == TA.CORRECT["plus"][3:13]                         # primer part printed before the product
    # candidates B and C of round 14 are not the printed frame
    b = TA.rc_dna(TA.CORRECT["plus"][13:58])
    assert b != tr("".join(minus_d)) and TA.CORRECT["minus"][14:59] != tr("".join(minus_d))


# ---- round 17: conditional within-triplet statistic, exact sampler, and the failure of the old pair ----
def test_conditional_pair_moments_match_brute_force():
    import itertools
    import math
    from analysis import within_triplet_test as W
    rng = np.random.default_rng(0)
    w = rng.uniform(0.02, 0.6, 12)
    Ek, Vk = W.block_pair_moments(w, W.make_blocks(12), 5)
    for k in (2, 3, 5):
        subs = list(itertools.combinations(range(12), k))
        pr = np.array([np.prod(w[list(s)]) for s in subs])
        pr /= pr.sum()
        t = np.array([sum(math.comb(sum(1 for j in s if j // 3 == b), 2) for b in range(4)) for s in subs])
        assert Ek[k] == pytest.approx((pr * t).sum(), rel=1e-9)
        assert Vk[k] == pytest.approx((pr * t ** 2).sum() - (pr * t).sum() ** 2, rel=1e-9)


def test_exact_conditional_sampler_and_successive_sampling_differs():
    import itertools
    from analysis import within_triplet_test as W
    w = np.array([0.05, 0.1, 0.3, 0.5, 1.0, 0.02])
    subs = list(itertools.combinations(range(6), 3))
    pr = np.array([np.prod(w[list(s)]) for s in subs])
    pr /= pr.sum()
    S = W.sample_conditional_bernoulli(w, np.full(300000, 3), np.random.default_rng(1))
    assert (S.sum(axis=1) == 3).all()
    emp = np.array([np.mean(S[:, list(s)].all(axis=1)) for s in subs])
    assert np.abs(emp - pr).max() < 0.004                       # Monte Carlo error about 0.0009
    # successive weighted sampling (numpy choice without replacement) is a different law (ledger C-83)
    w4 = np.array([0.05, 0.2, 1.0, 3.0])
    p = w4 / w4.sum()
    s2 = list(itertools.combinations(range(4), 2))
    cond = np.array([w4[a] * w4[b] for a, b in s2])
    cond /= cond.sum()
    succ = np.array([p[a] * p[b] / (1 - p[a]) + p[b] * p[a] / (1 - p[b]) for a, b in s2])
    assert np.isclose(succ.sum(), 1.0) and np.abs(cond - succ).max() > 0.03


def test_triplet_statistic_separates_triplet_from_proximity_and_survives_independent_data():
    from analysis import triplet_scenarios as S
    from analysis import within_triplet_test as W
    rng = np.random.default_rng(21)
    N = 40000
    ind = W.frame_scan(S.gen_independent(rng, N, S.rates45(rng, "wobble"), 4.0))
    assert all(abs(ind[s]["ratio"] - 1) < 0.06 for s in (0, 1, 2))          # bias floor under independence
    trip = W.frame_scan(S.gen_triplet(rng, N))
    assert trip[0]["ratio"] > 2.0 and S.excess_ratio(trip) > 1.6
    prox = W.frame_scan(S.gen_proximity(rng, N))
    assert prox[0]["ratio"] > 2.0 and 0.9 < S.excess_ratio(prox) < 1.15
    floor = W.frame_scan(S.add_floor(rng, S.gen_triplet(rng, N), 0.03))
    assert floor[0]["ratio"] < trip[0]["ratio"] and S.excess_ratio(floor) > 1.6


def test_old_pair_is_fooled_by_within_triplet_rate_differences():
    """Documented failure (ledger C-84): independent errors whose rates differ inside triplets make
    clu_pos beat ind_pos by far more than the registered threshold of 10."""
    from analysis import triplet_scenarios as S
    rng = np.random.default_rng(5)
    for _ in range(3):
        r = np.clip(np.tile([0.02, 0.05, 0.16], S.T) * np.exp(rng.normal(0, 0.5, S.P)), 1e-4, 0.5)
        assert S.old_pair_dbic(S.gen_independent(rng, 50000, r)) > 100


# ---- round 18: GPT's hidden-class scenario, the cross-block diagnostic and the mechanical labels ----
def test_cross_block_expectations_match_brute_force():
    import itertools
    from analysis import within_triplet_test as W
    rng = np.random.default_rng(2)
    w = rng.uniform(0.03, 0.7, 8)
    blocks = [[0, 1], [2, 3, 4], [5, 6, 7]]
    X = np.zeros((6, 8), bool)
    for r, k in enumerate([2, 3, 3, 4, 2, 5]):
        X[r, rng.choice(8, k, replace=False)] = True
    res = W.cross_block_ratios(X, blocks, w)
    exp = np.zeros((3, 3))
    for kk in X.sum(axis=1):
        subs = list(itertools.combinations(range(8), kk))
        pr = np.array([np.prod(w[list(s)]) for s in subs])
        pr /= pr.sum()
        for s, p in zip(subs, pr):
            c = [sum(1 for j in s if j in b) for b in blocks]
            for a in range(3):
                for b in range(3):
                    if a != b:
                        exp[a, b] += p * c[a] * c[b]
    assert np.abs(exp - res["expected"]).max() < 1e-10


def test_gpt_hidden_profile_scenario_is_reproduced_and_flagged():
    """Ledger C-89: independent errors inside two hidden read classes give R0 about 1.86 with controls below 1;
    the v0.2 rule called that a triplet-frame signature (E = 17 with the 0.05 floor). The cross-block spread
    D relative to the excess (G) flags it, and E is NOT ESTIMABLE (None) when both controls are below 1."""
    from analysis import triplet_scenarios as S
    from analysis import within_triplet_test as W
    rng = np.random.default_rng(31)
    for arr in ("alternating", "contiguous", "random"):
        X = S.gen_hidden_profiles(rng, 30000, arrangement=arr)
        sc, D, lab, info = S.label_X(X)
        assert 1.78 < sc[0]["ratio"] < 1.92
        assert info["G"] > 0.8 and lab.startswith("excess with cross-block structure"), (arr, lab, info)
        if arr == "alternating":
            assert 0.70 < sc[1]["ratio"] < 0.82 and 0.68 < sc[2]["ratio"] < 0.80   # GPT: 0.77 and 0.75
            assert W.contrast_E(sc) is None


def test_mechanical_labels_on_core_scenarios():
    from analysis import triplet_scenarios as S
    rng = np.random.default_rng(32)
    N = 30000
    lab = lambda X: S.label_X(X)[2]
    assert lab(S.gen_independent(rng, N, S.rates45(rng, "wobble"), 4.0)) == "no interpretable excess"
    assert lab(S.gen_triplet(rng, N)).startswith("triplet-frame co-occurrence pattern")
    assert lab(S.gen_full_triplet(rng, N, 0.05)).startswith("triplet-frame co-occurrence pattern")
    assert lab(S.gen_proximity(rng, N)).startswith("co-occurrence pattern without triplet-frame contrast")
    assert lab(S.gen_triplet_phase(rng, N, 1)).startswith("excess strongest in a shifted frame")
    assert lab(S.gen_triplet_phase(rng, N, 2)).startswith("excess strongest in a shifted frame")


def test_contrast_E_floor_is_the_registered_one():
    from analysis import within_triplet_test as W
    mk = lambda a, b, c: {0: dict(ratio=a), 1: dict(ratio=b), 2: dict(ratio=c)}
    assert W.contrast_E(mk(1.86, 0.77, 0.75)) is None            # both controls below 1: not estimable
    assert W.contrast_E(mk(1.86, 1.03, 1.01)) is None            # below the 0.05 floor: not estimable
    assert W.contrast_E(mk(3.0, 2.0, 1.5)) == pytest.approx(2.0)


def test_cross_spread_keeps_zero_pairs_and_counts_them():
    """Ledger C-101 (GPT round 19): the v0.3 statistic dropped pairs of blocks with no observed pair; D now keeps
    them (pseudocount) and the number of pairs, of pairs with O = 0 and of pairs with E = 0 is reported."""
    from analysis import within_triplet_test as W
    rng = np.random.default_rng(41)
    X = np.zeros((3000, 45), dtype=bool)
    X[:, 0] = rng.random(3000) < 0.02            # errors only in triplets 0, 1 and 2
    X[:, 3] = rng.random(3000) < 0.02
    X[:, 6] = rng.random(3000) < 0.02
    X[:, 7] = rng.random(3000) < 0.02
    X[0, 9] = True                               # one error in a fourth triplet, so that the weights are defined
    sp = W.cross_spread(X, W.MINUS_BLOCKS)
    assert sp["n_pairs"] == 105 and sp["n_zero_O"] > 0 and np.isfinite(sp["D"])
    assert sp["n_zero_O"] + sp["n_zero_E"] <= sp["n_pairs"]
    assert len(W.PLUS_BLOCKS) == 13 and W.cross_spread(X, W.PLUS_BLOCKS)["n_pairs"] == 78      # legacy 45-column geometry
    X39, Xh = W.plus_matrix(np.pad(X, ((0, 0), (0, 0))))
    assert X39.shape[1] == 39 and Xh.shape[1] == 6 and len(W.PLUS39_BLOCKS) == 13
    assert sum(len(b) for b in W.make_blocks(45, W.PLUS_SEGMENTS)) == 45
    assert sum(len(b) == 3 for b in W.make_blocks(45, W.PLUS_SEGMENTS)) == 13


def test_gpt_parity_scenario_is_reproduced_and_is_the_identifiability_limit():
    """Ledger C-99: hidden 15-bit profiles with an even number of ones (pairwise-balanced) give R0 about 1.8,
    R1 and R2 about 1.24, D about 0.02, G about 0.025, E about 3.3 (GPT: 1.795, 1.236, 1.245, 0.0195, 0.0245,
    3.249). The proposed v0.3 label calls this a triplet-frame pattern, D against its own null sees nothing,
    which is the limit written into PREREG section 5 and the reason the labels are inactive."""
    from analysis import triplet_scenarios as S
    from analysis import within_triplet_test as W
    rng = np.random.default_rng(42)
    X = S.gen_parity(rng, 50000)
    rep = W.descriptive_report(X, B=0)
    assert 1.70 < rep["R0"] < 1.90 and 1.15 < rep["R1"] < 1.35 and 1.15 < rep["R2"] < 1.35
    assert 2.8 < rep["E"] < 3.9 and rep["D"] < 0.05 and rep["G"] < 0.06
    assert S.label_X(X)[2].startswith("triplet-frame co-occurrence pattern")
    cs = W.cross_structure(X[:20000], W.MINUS_BLOCKS, B=20, seed=1)
    assert 0.5 < cs["ratio_to_null"] < 1.6 and cs["D"] < 0.06


def test_low_rate_independent_errors_give_few_false_labels_at_realistic_rates():
    """Ledger C-100: GPT found that independent errors at rate 0.005 in 50,000 reads get a structure label in
    about 9 of 100 replicates because the expected pair counts are small. Here: rate 0.005 gives 3 to 25 of
    100 non-trivial labels, rates 0.02 and 0.05 (the order of magnitude of the real files) none."""
    from analysis import triplet_scenarios as S
    rng = np.random.default_rng(43)
    nontrivial = lambda rate: sum(S.label_X(S.gen_rate(rng, 50000, rate))[2] != "no interpretable excess" for _ in range(100))
    assert 3 <= nontrivial(0.005) <= 25
    assert nontrivial(0.02) == 0 and nontrivial(0.05) == 0


def test_plus_geometry_independent_and_clustered():
    from analysis import triplet_scenarios as S
    from analysis import within_triplet_test as W
    rng = np.random.default_rng(44)
    rep = W.descriptive_report(S.gen_rate(rng, 30000, 0.03), geometry="plus")
    assert abs(rep["R0"] - 1) < 0.1 and abs(rep["R1"] - 1) < 0.1 and rep["n_pairs"] == 78 and "hexamer" in rep
    rep = W.descriptive_report(S.gen_triplet(rng, 30000), geometry="plus")
    assert rep["R0"] > 1.5 and rep["R0"] > rep["R1"] and rep["R0"] > rep["R2"]


def test_descriptive_report_has_no_label_and_labels_are_inactive():
    from analysis import within_triplet_test as W
    from analysis import triplet_scenarios as S
    assert W.LABELS_ACTIVE is False
    rep = W.descriptive_report(S.gen_rate(np.random.default_rng(45), 20000, 0.03))
    assert not any("label" in k for k in rep) and "E" in rep and "n_zero_O" in rep


def test_barcodes_of_the_real_run_are_the_supplement_barcodes():
    """Ledger C-96: every modal 5' string, and the reverse complement of every modal 3' string, of the seven files
    (maintainer's run, analysis/results/EXTRA_NT_RESULT_run1.md) is in the barcode list of Supplementary page 75."""
    import re
    lst = "ATCACG CGATGT TTAGGC TGACCA ACAGTG GCCAAT CAGATC ACTTGA GATCAG TAGCTT GGCTAC CTTGTA AGTCAA AGTTCC".split()
    rc = lambda s: s[::-1].translate(str.maketrans("ACGT", "TGCA"))
    txt = open("analysis/results/EXTRA_NT_RESULT_run1.md", encoding="utf-8").read()
    blocks = re.split(r"\n## ", txt)[1:8]
    assert len(blocks) == 7
    for b in blocks:
        five = re.search(r"5' extra.*?five most common: \[\('([ACGT]+)'", b, re.S).group(1)
        three = re.search(r"3' extra.*?five most common: \[.*?\('([ACGT]{6})',", b, re.S).group(1)
        assert five in lst and rc(three) in lst


def test_hexamer_is_taken_out_before_the_triplet_statistics():
    """Ledger C-106, X-44 (GPT round 19): in the 45-column code the hexamer errors were part of k_r and of the null, so a
    burst of hexamer errors changed R0 of independent triplets (0.47 to 0.85 in the pilot). With the 39-column matrix
    the triplet statistics do not depend on the hexamer, and a real triplet pattern survives a hexamer burst."""
    from analysis import triplet_scenarios as S
    from analysis import within_triplet_test as W
    rng = np.random.default_rng(61)
    X = S.gen_hexamer(rng, 40000, "burst", high=0.9)
    old = W.frame_scan(X, segments=W.PLUS_SEGMENTS)[0]["ratio"]
    rep = W.descriptive_report(X, geometry="plus")
    assert old < 0.75, old                                      # the leak of the legacy 45-column path
    assert 0.9 < rep["R0"] < 1.1 and 0.9 < rep["R1"] < 1.1 and 0.9 < rep["R2"] < 1.1
    assert rep["hexamer"]["var_ratio"] > 3                       # and the hexamer burst is reported on its own
    Y = S.gen_hexamer(rng, 40000, "burst", high=0.9, triplets=S.gen_triplet(rng, 40000)[:, W.PLUS_COLUMNS])
    rep = W.descriptive_report(Y, geometry="plus")
    assert rep["R0"] > 2 and rep["R0"] > rep["R1"] and rep["R0"] > rep["R2"]
    Z = S.gen_hexamer(rng, 40000, "independent")
    assert 0.9 < W.hexamer_report(W.plus_matrix(Z)[1])["var_ratio"] < 1.1
    with pytest.raises(ValueError):
        W.plus_matrix(np.zeros((10, 44), bool))


def test_refit_null_is_closer_to_one_for_independent_errors():
    """Ledger C-107: with the fitted rates held fixed, D / null mean is below 1 for independent errors (the observed D
    is computed from rates fitted to the same data); the null that refits the rates on every draw removes this."""
    from analysis import triplet_scenarios as S
    from analysis import within_triplet_test as W
    rng = np.random.default_rng(62)
    fixed, refit = [], []
    for k in range(5):
        X = S.gen_rate(rng, 20000, 0.05)
        fixed.append(W.cross_structure(X, W.MINUS_BLOCKS, B=40, seed=k)["ratio_to_null"])
        r = W.cross_structure(X, W.MINUS_BLOCKS, B=40, seed=k, refit=True)
        refit.append(r["ratio_to_null"])
        assert r["refit"] is True
    assert np.mean(refit) - np.mean(fixed) > 0.05 and 0.9 < np.mean(refit) < 1.1


def test_gpt_independent_implementation_gives_the_same_D():
    """Ledger C-109: GPT's own implementation of E_ab and D (rounds/raw/round20_gpt_independent_d_null.py, round 19; the
    four functions below are copied from it, numpy only) gives the same D as analysis/within_triplet_test.py on the
    same error matrix, and the same value on its own data sets (rate 0.005: 0.330292872781, rate 0.02: 0.067121152704)."""
    from analysis import within_triplet_test as W

    def elem_sym(w, kmax):
        e = np.zeros(kmax + 1); e[0] = 1.0
        for x in w: e[1:] += x * e[:-1]
        return e

    def pi_pairs(w, kmax):
        P = len(w); ek = elem_sym(w, kmax); out = np.zeros((kmax + 1, P, P))
        for i in range(P):
            for j in range(i + 1, P):
                er = elem_sym(np.delete(w, [i, j]), max(kmax - 2, 0))
                for k in range(2, kmax + 1):
                    if ek[k] > 0: out[k, i, j] = out[k, j, i] = w[i] * w[j] * er[k - 2] / ek[k]
        return out

    def make_E(k, w, blocks):
        km = int(k.max()); nk = np.bincount(k, minlength=km + 1).astype(float)
        pm = (nk[:, None, None] * pi_pairs(w, km)).sum(axis=0)
        return np.array([[pm[np.ix_(blocks[a], blocks[b])].sum() if a != b else 0.0 for b in range(len(blocks))] for a in range(len(blocks))])

    def D_of(X, blocks):
        q = np.clip(X.mean(0), 1e-6, .999); w = q / (1 - q); k = X.sum(1)
        C = np.stack([X[:, b].sum(1) for b in blocks], axis=1).astype(np.float64)
        O = C.T @ C; np.fill_diagonal(O, 0)
        E = make_E(k, w, blocks); ii = np.triu_indices(len(blocks), 1)
        return np.std(np.log((O[ii] + 0.5) / (E[ii] + 0.5)))

    rng = np.random.default_rng(63)
    blocks = [list(range(i * 3, i * 3 + 3)) for i in range(15)]
    for X in (rng.random((6000, 45)) < 0.03, rng.random((6000, 45)) < np.repeat(rng.choice([0.01, 0.1], (6000, 15)), 3, axis=1)):
        assert abs(D_of(X, blocks) - W.cross_spread(X, W.MINUS_BLOCKS)["D"]) < 1e-12
    gx = np.random.default_rng(300).random((50000, 45)) < 0.005          # GPT's make_X('ind', .005, seed 300)
    assert abs(W.cross_spread(gx, W.MINUS_BLOCKS)["D"] - 0.330292872781) < 1e-9


def test_gpt_refit_rows_reproduce_his_summary_table():
    """Ledger C-114: the table in GPT's round-20 summary equals the one recomputed from his row-level file."""
    import json
    from pathlib import Path

    d = Path("rounds/raw/round20_gpt_refit_run")
    rows = [json.loads(line) for line in (d / "round20_independent_40xB1000_N20k_rows.jsonl").read_text(encoding="utf-8").splitlines() if line.strip()]
    assert len(rows) == 40 and all(r["B"] == 1000 and r["N"] == 20000 for r in rows)
    assert max(abs(r["ratio"] - r["D"] / r["null_mean"]) for r in rows) < 1e-8
    expected = {0.005: (0.998, 6, 0), 0.01: (1.010, 6, 1), 0.02: (1.011, 5, 0), 0.05: (1.038, 8, 1)}
    for rate, (mean_ratio, n_above_1, n_above_p975) in expected.items():
        r = [x for x in rows if x["rate"] == rate]
        assert len(r) == 10
        assert round(float(np.mean([x["ratio"] for x in r])), 3) == mean_ratio
        assert sum(x["ratio"] > 1 for x in r) == n_above_1
        assert sum(x["D"] > x["p975"] for x in r) == n_above_p975
    # the stored null_seed of global_index 33 is a labelling error (X-48): the other 39 rows are not affected
    assert rows[33]["global_index"] == 33 and rows[33]["null_seed"] == 21271546


def test_parity_replicates_script_runs_and_summarises():
    from analysis import parity_replicates as PR

    rows = PR.run(N=4000, K=2, B=12, seed=5, verbose=False)
    s = PR.summary(rows)
    assert s["K"] == 2 and 0.5 < s["ratio_min"] <= s["ratio_max"] < 3 and 0 <= s["above_p975"] <= 2


def test_gpt_scale_rows_reproduce_his_table():
    """Ledger C-118: the 500,000-read table of GPT's summary equals the one recomputed from his keyed row file."""
    import json
    from pathlib import Path

    d = Path("rounds/raw/round21_gpt_scale_run")
    rows = [json.loads(x) for x in (d / "round21_independent_runs_keyed.jsonl").read_text(encoding="utf-8").splitlines() if x.strip()]
    assert len(rows) == 30 and len({r["dataset_id"] for r in rows}) == 30
    assert all(r["N"] == 500000 and r["B"] == 1000 for r in rows)
    assert max(abs(r["ratio"] - r["D"] / r["null_mean"]) for r in rows) < 1e-8
    expected = {0.005: (0.981428, 3), 0.02: (1.001697, 6), 0.05: (1.020073, 5)}
    for rate, (mean_ratio, n_above_1) in expected.items():
        r = [x for x in rows if x["rate"] == rate]
        assert len(r) == 10
        assert round(float(np.mean([x["ratio"] for x in r])), 6) == mean_ratio
        assert sum(x["ratio"] > 1 for x in r) == n_above_1
        assert sum(x["D"] > x["p975"] for x in r) == 0
    summary = json.loads((d / "round21_scale_run_results.json").read_text(encoding="utf-8"))
    keys = ("rate", "data_seed", "null_seed", "D", "null_mean", "ratio", "null_sd", "p975", "exceed", "B", "N")
    stored = [x for k in ("0.005", "0.02", "0.05") for x in summary["independent"][k]["rows"]]
    assert all(all(a[k] == b[k] for k in keys) for a, b in zip(stored, rows))


def test_gpt_parity_null_values_reproduce_his_summary():
    """Ledger C-119: mean, SD, 97.5th percentile, ratio and exceed count of the 1000 stored parity null values."""
    import json
    from pathlib import Path

    d = Path("rounds/raw/round21_gpt_scale_run")
    v = np.array([float(x) for x in (d / "round21_parity_N500k_null_values_B1000.txt").read_text(encoding="utf-8").split()])
    j = json.loads((d / "round21_parity_N500k_B1000.json").read_text(encoding="utf-8"))
    assert len(v) == 1000 == j["B"]
    assert v.mean() == pytest.approx(j["null_mean"], rel=1e-9)
    assert v.std() == pytest.approx(j["null_sd"], rel=1e-9)
    assert np.quantile(v, 0.975) == pytest.approx(j["null_p975"], rel=1e-9)
    assert j["D"] / v.mean() == pytest.approx(j["ratio"], rel=1e-9)
    assert int((v >= j["D"]).sum()) == j["exceed"] == 1


def test_null_sampler_crosscheck_pooling_and_run(tmp_path):
    from analysis import null_sampler_crosscheck as NC
    from analysis import triplet_scenarios as S

    p = NC.pooled([(100, 1.0, 0.1, 1.2), (300, 2.0, 0.1, 1.4)])
    assert p["B"] == 400 and p["mean"] == pytest.approx(1.75) and p["p975"] == pytest.approx(1.35)
    assert p["sd"] == pytest.approx(np.sqrt(0.01 + 0.1875))  # within plus between variance
    X = S.gen_rate(np.random.default_rng(3), 3000, 0.03)
    path = tmp_path / "m.bin"
    X.astype(np.uint8).tofile(path)
    ext = np.random.default_rng(4).normal(0.3, 0.02, 200)
    r = NC.run(str(path), 3000, ext, chunk=10, chunks=2, seed=1, verbose=False)
    assert r["mine"]["B"] == 20 and np.isfinite(r["D"]) and np.isfinite(r["mean_diff_in_se"])


def test_ledger_is_consistent_and_the_checker_catches_problems():
    from analysis import check_ledger as CL

    problems, counts = CL.check()
    assert problems == [] and counts["claims"] >= 121
    bad = {
        "claims": [
            {"id": "C-1", "text": "x", "type": "observation", "confidence": "high", "status": "superseded",
             "sources": ["S-9"], "checked_by": {}, "round": 1},
            {"id": "C-1", "text": "y", "type": "rumour", "confidence": "high", "status": "agreed",
             "sources": [], "checked_by": {}, "round": 1},
        ],
        "sources": [{"id": "S-1", "ref": "r", "identifier": "i", "kind": "other", "checked_by": {},
                     "status": "unverified", "notes": ""}],
        "disagreements": [], "corrections": [{"id": "X-1", "by": "claude", "was": "a", "now": "b", "round": 1, "where_fixed": " "}],
    }
    text = " ".join(CL.check(bad)[0])
    for expected in ("duplicate id", "unknown source S-9", "without an existing superseded_by", "type 'rumour'", "where_fixed is empty"):
        assert expected in text


def test_make_figures_writes_four_pngs(tmp_path):
    pytest.importorskip("matplotlib")
    from analysis import make_figures as MF

    paths = MF.main(tmp_path)
    assert len(paths) == 4
    for p in paths:
        assert p.exists() and p.read_bytes()[:8] == b"\x89PNG\r\n\x1a\n" and p.stat().st_size > 20000
    card = MF.social_preview(tmp_path)
    head = card.read_bytes()
    assert head[:8] == b"\x89PNG\r\n\x1a\n"
    assert int.from_bytes(head[16:20], "big") == 1280 and int.from_bytes(head[20:24], "big") == 640
    assert card.stat().st_size < 1_000_000


def test_empty_k2_is_not_estimable_and_the_report_gives_both_nulls():
    from analysis import within_triplet_test as W

    rng = np.random.default_rng(1)
    one = np.zeros((1000, 45), dtype=bool)
    one[np.arange(300), rng.integers(0, 45, 300)] = True           # no read has two errors
    for X in (np.zeros((50, 45), dtype=bool), one):
        for refit in (False, True):
            r = W.cross_structure(X, W.MINUS_BLOCKS, B=5, seed=1, refit=refit)
            assert r["estimable"] is False and r["null_mean"] is None and r["ratio_to_null"] is None
        rep = W.descriptive_report(X, B=5, seed=1)
        assert rep["null_refit"]["estimable"] is False and rep["null_fixed"]["estimable"] is False
    Y = np.random.default_rng(2).random((3000, 45)) < 0.03
    rep = W.descriptive_report(Y, B=20, seed=3)
    assert rep["null_refit"]["refit"] is True and rep["null_fixed"]["refit"] is False and rep["null"] is rep["null_refit"]
    again = W.cross_structure(Y, W.MINUS_BLOCKS, B=20, seed=3, refit=True)
    assert again["null_mean"] == rep["null_refit"]["null_mean"] and again["estimable"] is True


def test_toy_case_L12_full_enumeration_matches_the_table_of_gpt_and_both_samplers():
    """GPT round 22: L = 12, 4 blocks of 3, error counts (1, 2, 3), 174,240 states. The exact law of D (fixed E,
    pseudocount 0.5, ddof 0) by full enumeration reproduces his table; the repository's sequential sampler and a
    sampler built on the block factorisation P(c_1..c_T | k) = prod e_{c_t}(w_Bt) / e_k(w) agree with it."""
    import itertools
    from analysis import within_triplet_test as W

    w = np.array([0.4, 0.8, 1.3, 0.6, 1.1, 0.5, 1.5, 0.7, 0.9, 0.3, 1.2, 0.55])
    blocks = [list(range(3 * i, 3 * i + 3)) for i in range(4)]
    ks = (1, 2, 3)
    iu = np.triu_indices(4, 1)

    def subsets(k):
        S = np.array([[1.0 if j in c else 0.0 for j in range(12)] for c in itertools.combinations(range(12), k)])
        p = np.prod(np.where(S > 0, w, 1.0), axis=1)
        return np.stack([S[:, b].sum(axis=1) for b in blocks], axis=1), p / p.sum()

    (C1, p1), (C2, p2), (C3, p3) = (subsets(k) for k in ks)
    assert len(p1) * len(p2) * len(p3) == 174240
    O = (C1[:, None, None, :, None] * C1[:, None, None, None, :] + C2[None, :, None, :, None] * C2[None, :, None, None, :]
         + C3[None, None, :, :, None] * C3[None, None, :, None, :])
    P = (p1[:, None, None] * p2[None, :, None] * p3[None, None, :]).ravel()
    Ev = W._expected_cross(W.pair_inclusion_probabilities(w, 3), np.array([0.0, 1, 1, 1]), blocks)[iu]
    D = np.log((O[..., iu[0], iu[1]].reshape(-1, 6) + 0.5) / (Ev + 0.5)).std(axis=1)
    order = np.argsort(D)
    cum = np.cumsum(P[order])
    mean = float((D * P).sum())
    sd = float(np.sqrt(((D - mean) ** 2 * P).sum()))
    q = lambda a: float(D[order][np.searchsorted(cum, a)])
    assert (round(mean, 5), round(sd, 5)) == (0.60721, 0.08183)
    assert (round(q(0.025), 5), round(q(0.5), 5), round(q(0.975), 5)) == (0.45042, 0.61907, 0.73947)

    def spread_of(Y):                                    # Y: (n, 3, 12) boolean, one row per draw
        C = Y.reshape(len(Y), 3, 4, 3).sum(axis=3).astype(float)
        Od = np.einsum("nra,nrb->nab", C, C)[:, iu[0], iu[1]]
        return np.log((Od + 0.5) / (Ev + 0.5)).std(axis=1)

    n = 20000
    rng = np.random.default_rng(7)
    seq = W.sample_conditional_bernoulli(w, np.tile(ks, n), rng).reshape(n, 3, 12)
    # block factorisation: counts per block with weight prod_t e_{c_t}(w_Bt), then the positions inside each block
    def esym(wb, c):
        return sum(np.prod([wb[j] for j in comb]) for comb in itertools.combinations(range(len(wb)), c))

    blk = np.zeros((n, 3, 12), dtype=bool)
    for r, k in enumerate(ks):
        comps = [c for c in itertools.product(range(4), repeat=4) if sum(c) == k]
        pc = np.array([np.prod([esym(w[blocks[t]], c[t]) for t in range(4)]) for c in comps])
        pc /= pc.sum()
        pick = rng.choice(len(comps), size=n, p=pc)
        for t in range(4):
            wb = w[blocks[t]]
            for c in range(4):
                rows = np.nonzero(np.array([comps[i][t] for i in pick]) == c)[0]
                if c == 0 or len(rows) == 0:
                    continue
                combs = list(itertools.combinations(range(3), c))
                pw = np.array([np.prod(wb[list(cb)]) for cb in combs])
                ch = rng.choice(len(combs), size=len(rows), p=pw / pw.sum())
                for ci, cb in enumerate(combs):
                    for pos in cb:
                        blk[rows[ch == ci], r, blocks[t][pos]] = True
    for Y in (seq, blk):
        assert (Y.sum(axis=2) == np.array(ks)).all()
        d = spread_of(Y)
        assert abs(d.mean() - mean) < 0.004 and abs(d.std() - sd) < 0.004
        assert abs(np.quantile(d, 0.975) - q(0.975)) < 0.02


def test_parity_replicates_designs_have_the_stated_marginal_rate():
    from analysis import parity_replicates as PR

    cold, hot = PR.matched_rates(0.05)
    assert abs(hot / cold - 30.0) < 1e-9 and abs((hot + cold) / 2 - 0.05) < 1e-12
    assert (round(PR.matched_rates(0.02)[0], 5), round(PR.matched_rates(0.02)[1], 5)) == (0.00129, 0.03871)
    rng = np.random.default_rng(5)
    for design, rate, target in (("parity", None, 0.0775), ("matched", 0.02, 0.02), ("independent", 0.05, 0.05)):
        X = PR.generate(design, rate, rng, 20000)
        assert abs(X.mean() - target) < 0.15 * target
    with pytest.raises(ValueError):
        PR.generate("other", 0.02, rng, 10)


# ---- alignment signature (round 24): exhaustive reference for the S2 rule, PREREG v0.7 ----
def test_alignment_class_rule_on_the_homopolymer_examples():
    from analysis import alignment_signature as A
    c = A.classify("AAAA", "AAAAA")  # GPT's example: five places for one inserted A
    assert (c["n_opt"], c["n_raw"], c["n_class"], c["usable_raw"], c["usable_class"]) == (5, 5, 1, False, True)
    assert A.classify("ACGT", "AGT")["usable_raw"] and A.classify("ACGT", "AGT")["usable_class"]
    # all six ways to delete two of four A are one class (a shift merges two blocks but none splits one)
    c = A.classify("AAAA", "AA")
    assert (c["n_opt"], c["n_class"]) == (6, 1)
    # GPT's step-wise left normalisation is not a canonical form: two stopping points in one class
    c = A.classify("AAAA", "AAAAAC")
    assert (c["n_opt"], c["n_leftfirst"], c["n_class"]) == (5, 2, 1)
    # AC against CA: two mismatches, or an insertion with a deletion on either side of the match: three classes
    assert A.classify("AC", "CA")["n_class"] == 3 and A.classify("ACG", "CAG")["n_opt"] == 3
    # more than 64 optima: exact count, flagged, never cut
    c = A.classify("AAAAAAAAAA", "AAAAA")
    assert c["overflow"] and c["n_opt"] == 252 and not c["usable_class"]


def test_alignment_classes_exhaustive_small_alphabet():
    import itertools
    from analysis import alignment_signature as A
    for L in (3, 4, 5):
        for ref in map("".join, itertools.product("AC", repeat=L)):
            for m in range(max(1, L - 2), L + 3):
                for read in map("".join, itertools.product("AC", repeat=m)):
                    alns = A.optimal_alignments(ref, read)
                    assert len(alns) == A.optimum(ref, read)[1]
                    assert all(A.replay(ref, read, o) and A.cost_of(o) == A.cost_of(alns[0]) for o in alns)
                    classes = A.shift_classes(ref, read, alns)
                    assert sum(len(k) for k in classes) == len(alns)             # a partition
                    assert set().union(*classes) == set(alns)
                    for k in classes:                                            # members share what a shift keeps
                        inv = {("".join(sorted("".join(e[2] for e in A.events(ref, read, o) if e[0] == "I"))),
                                "".join(sorted("".join(e[2] for e in A.events(ref, read, o) if e[0] == "D"))),
                                tuple(e for e in A.events(ref, read, o) if e[0] == "X")) for o in k}
                        assert len(inv) == 1
                    c = A.classify(ref, read)
                    assert c["n_class"] == len(classes) <= c["n_leftfirst"] <= c["n_raw"]


def test_alignment_rule_on_the_real_references():
    from analysis import alignment_signature as A
    from analysis.track_a_authors_filter import CORRECT
    ref = CORRECT["plus"]
    raw_ok = cls_ok = 0
    for i in range(0, 74, 3):                      # every third single-base deletion
        c = A.classify(ref, ref[:i] + ref[i + 1:], window=A.WINDOW)
        raw_ok += c["usable_raw"]
        cls_ok += c["usable_class"]
        assert c["n_class_window"] <= c["n_class"]
    assert cls_ok == len(range(0, 74, 3)) and raw_ok < cls_ok   # homopolymers make the v0.6 rule throw reads away


def test_alignment_test_vectors_are_committed_and_reproducible():
    import hashlib
    import pathlib
    from analysis import alignment_signature as A
    assert A.build_vectors() == A.build_vectors()
    d = pathlib.Path("analysis/results")
    vec = [tuple(l.split("\t")) for l in (d / "alignment_test_vectors.tsv").read_text(encoding="utf-8").splitlines()[1:]]
    out = A.run_vectors(vec)
    assert out == (d / "alignment_test_vectors.reference_output.tsv").read_text(encoding="utf-8")
    assert hashlib.sha256(out.encode()).hexdigest() == (d / "alignment_test_vectors.reference_output.sha256").read_text().split()[0]
    assert len(vec) == 200 and out.count("\n") == 201
    rows = [l.split("\t") for l in out.splitlines()[1:]]
    assert sum(r[1] == "64" for r in rows) >= 1 and sum(r[1] == "65" and r[2] == "1" for r in rows) == 1  # both sides of the limit
    assert len({tuple(r[4:8]) for r in rows if r[2] == "0" and r[4] != "1"}) >= 2  # the window-end columns carry information
    assert [r[0] for r in rows[:3]] == ["hand-000", "hand-001", "hand-002"]


def test_alignment_shift_edges_are_not_reversible_and_the_closure_is_needed():
    """GPT, round 24: every move should be reversible. It is not: a move that merges two gap blocks has no
    inverse single move, which is why the classes are the components of the symmetric closure (X-52)."""
    import itertools
    from analysis import alignment_signature as A
    edges = no_inverse = 0
    for L in (3, 4, 5):
        for ref in map("".join, itertools.product("AC", repeat=L)):
            for m in range(max(1, L - 2), L + 3):
                for read in map("".join, itertools.product("AC", repeat=m)):
                    alns = set(A.optimal_alignments(ref, read))
                    for o in alns:
                        for n in A.neighbours(ref, read, o):
                            edges += 1
                            assert n in alns and A.cost_of(n) == A.cost_of(o) and A.replay(ref, read, n)
                            if o not in A.neighbours(ref, read, n):
                                no_inverse += 1
                                assert len(A._runs(n)) < len(A._runs(o))   # only merges lack an inverse
    assert edges > 10000 and no_inverse > 0


def test_blind_aligner_agrees_with_the_reference_implementation(tmp_path):
    """The blind re-implementation (written from ALIGNMENT_SPEC.md alone) and analysis/alignment_signature.py give
    byte-identical output on the committed vectors (ledger C-143)."""
    import subprocess
    import sys
    out = tmp_path / "blind_output.tsv"
    r = subprocess.run([sys.executable, "-I", "analysis/results/blind_aligner_round25/aligner.py",
                        "analysis/results/alignment_test_vectors.tsv", str(out)], capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    assert out.read_text(encoding="utf-8") == open(
        "analysis/results/alignment_test_vectors.reference_output.tsv", encoding="utf-8").read()
    assert "overflow 2" in r.stderr


def test_aa_aaaa_one_class_mixes_block_structures_and_the_nomerge_variant_splits_it():
    """GPT, round 25: reference AA, read AAAA. =I=I and ==II are one class although they have two and one gap blocks
    (ledger C-148); the no-merge variant gives two classes, as written in ALIGNMENT_SPEC.md section 5."""
    from analysis import alignment_signature as A
    for ref, read, rep in (("AA", "AAAA", "II=="), ("AAAA", "AA", "DD==")):
        alns = sorted(A.optimal_alignments(ref, read))
        assert len(alns) == 6
        cl = A.shift_classes(ref, read, alns)
        nm = A.shift_classes(ref, read, alns, merge=False)
        assert len(cl) == 1 and len(nm) == 2
        assert {A.blocks_and_events(ref, read, o)[0] for o in alns} == {1, 2}
        assert [A.representative(k) for k in cl] == [rep]
        assert all(len({A.blocks_and_events(ref, read, o)[0] for o in k}) == 1 for k in nm)
    alns = A.optimal_alignments("AA", "AAAA")
    nm = {frozenset(k) for k in A.shift_classes("AA", "AAAA", alns, merge=False)}
    assert nm == {frozenset({"==II", "=II=", "II=="}), frozenset({"=I=I", "I=I=", "I==I"})}
    c = A.classify("AA", "AAAA", window=A.WINDOW)
    assert (c["n_class"], c["n_class_nomerge"], c["usable_class"], c["usable_nomerge"]) == (1, 2, True, False)


def test_nomerge_classes_refine_the_classes_exhaustively_on_small_cases():
    """Without merge moves every class is cut into pieces exactly when it mixes numbers of gap blocks."""
    import itertools
    from analysis import alignment_signature as A
    mixed = 0
    for L in (2, 3, 4):
        for ref in map("".join, itertools.product("AC", repeat=L)):
            for m in range(max(1, L - 2), L + 3):
                for read in map("".join, itertools.product("AC", repeat=m)):
                    alns = A.optimal_alignments(ref, read)
                    cl = A.shift_classes(ref, read, alns)
                    nm = A.shift_classes(ref, read, alns, merge=False)
                    for k in cl:
                        inner = [g for g in nm if g <= k]
                        assert sum(len(g) for g in inner) == len(k)   # every no-merge class lies inside one class
                        if len({len(A._runs(o)) for o in k}) == 1:
                            assert inner == [k]
                        else:
                            assert len(inner) > 1
                            mixed += 1
    assert mixed > 0


def test_window_counts_for_short_references_are_one_only_below_13_bases():
    """GPT, round 25: ALIGNMENT_SPEC.md section 6 said the four counts are 1 for any reference shorter than 58 bases;
    that was wrong (ledger C-147, X-56). Below 13 bases the window events are empty, from 13 bases they are not."""
    from analysis import alignment_signature as A
    from analysis.track_a_authors_filter import CORRECT
    ref = CORRECT["minus"][:30]
    c = A.classify(ref, "GGGCTGCCAACCCAGGGCGGGCTCGATTCCG", window=A.WINDOW)
    assert (c["n_opt"], c["n_class"], c["n_class_window"], c["n_class_window_internal"],
            c["n_class_window_start"], c["n_class_window_end"]) == (4, 2, 2, 1, 2, 1)
    for L, empty in ((12, True), (13, False)):
        r = CORRECT["minus"][:L]
        q = r + ("A" if r[-1] != "A" else "C")        # one insertion at the end, place L
        ops = A.optimal_alignments(r, q)[0]
        assert (A.window_events(A.events(r, q, ops), A.WINDOW) == ()) == empty


def test_input_contract_is_enforced(tmp_path):
    import subprocess
    import sys
    from analysis import alignment_signature as A
    root = Path(__file__).resolve().parents[1]
    head = "id\treference\tread\n"
    bad = {"no header": "x\tAC\tAC\n", "wrong header": "id\tref\tread\nx\tAC\tAC\n", "empty line": head + "a\tAC\tAC\n\nb\tAC\tAC\n",
           "short row": head + "a\tAC\n", "four fields": head + "a\tAC\tAC\tAC\n", "empty field": head + "a\t\tAC\n",
           "lower case": head + "a\tac\tAC\n", "other letter": head + "a\tAC\tAN\n", "duplicate id": head + "a\tAC\tAC\na\tCA\tCA\n",
           "carriage return": head.replace("\n", "\r\n") + "a\tAC\tAC\r\n", "empty file": ""}
    for name, text in bad.items():
        p = tmp_path / "bad.tsv"
        p.write_bytes(text.encode())
        with pytest.raises(ValueError):
            A.read_vectors(p)
    p = tmp_path / "ok.tsv"
    p.write_text(head + "a\tAC\tCA\nb\tAA\tAAAA", encoding="utf-8")      # no newline after the last line is accepted
    assert A.read_vectors(p) == [("a", "AC", "CA"), ("b", "AA", "AAAA")]
    p = tmp_path / "bad2.tsv"
    p.write_text(head + "a\tAC\tAC\nb\tAC\n", encoding="utf-8")
    out = tmp_path / "out.tsv"
    r = subprocess.run([sys.executable, "-m", "analysis.alignment_signature", "--run", str(p), str(out)],
                       capture_output=True, text=True, cwd=root)
    assert r.returncode != 0 and "input error: line 3" in r.stderr and not out.exists()
    r = subprocess.run([sys.executable, "-m", "analysis.alignment_signature", "--run",
                        str(root / "analysis/results/alignment_test_vectors.tsv"), str(out)],
                       capture_output=True, text=True, cwd=root)
    assert r.returncode == 0 and out.read_bytes() == (root / "analysis/results/alignment_test_vectors.reference_output.tsv").read_bytes()


def _gpt_solver(patch_window_only=False):
    """GPT's program of round 25, lines 1 to 100 (the function solve); optionally patched to return the two
    window-only counts instead of the four window counts and the representatives."""
    root = Path(__file__).resolve().parents[1]
    code = "\n".join((root / "rounds/raw/round25_gpt_cross_aligner/round25_cross_aligner.py").read_text(encoding="utf-8").split("\n")[:100])
    if patch_window_only:
        old = "    return [nopt,0,len(reps),wc(13,58),wc(14,57),wc(13,57),wc(14,58),'|'.join(reps)]"
        assert code.count(old) == 1
        code = code.replace(old, "    return [nopt,0,len(reps),wc(13,13),wc(58,58)]").replace("return [nopt,1,'','','','','','']", "return [nopt,1,None,None,None]")
    ns = {}
    exec(compile(code, "gpt_cross_aligner", "exec"), ns)
    return ns


def test_gpt_cross_aligner_reproduces_the_reference_output_and_the_window_only_columns():
    """GPT's independent program gives byte-identical output on the 200 vectors (ledger C-146), and its window counts
    with the insertion range (13, 13) and (58, 58) equal the two window-only keys of classify (C-150)."""
    import csv
    from analysis import alignment_signature as A
    root = Path(__file__).resolve().parents[1]
    res = root / "analysis/results"
    ref_out = (res / "alignment_test_vectors.reference_output.tsv").read_bytes()
    assert (root / "rounds/raw/round25_gpt_cross_aligner/alignment_round25_gpt_crosscheck.tsv").read_bytes() == ref_out
    rows = list(csv.DictReader((res / "alignment_test_vectors.tsv").read_text(encoding="utf-8").splitlines(), delimiter="\t"))
    ns = _gpt_solver()
    lines = ["\t".join(ns["HEADER"])] + ["\t".join(str(x) for x in [r["id"]] + ns["solve"](r["reference"], r["read"])) for r in rows]
    assert ("\n".join(lines) + "\n").encode() == ref_out
    ns2 = _gpt_solver(patch_window_only=True)
    differ = 0
    for r in rows:
        h, m = ns2["solve"](r["reference"], r["read"]), A.classify(r["reference"], r["read"], window=A.WINDOW)
        if m["overflow"]:
            assert h[2] is None
            continue
        assert [h[0], h[2], h[3], h[4]] == [m["n_opt"], m["n_class"], m["n_class_window_start_only"], m["n_class_window_end_only"]]
        differ += m["n_class_window_start_only"] != m["n_class_window"] or m["n_class_window_end_only"] != m["n_class_window"]
    assert differ == 4


def test_spec_examples_are_not_vectors_and_the_sensitivity_file_holds_the_reported_numbers():
    from analysis import alignment_signature as A
    root = Path(__file__).resolve().parents[1]
    pairs = {(r, q) for _, r, q in A.read_vectors(root / "analysis/results/alignment_test_vectors.tsv")}
    assert ("AT", "TA") not in pairs and ("AA", "AAAA") not in pairs
    c = A.classify("AT", "TA", window=A.WINDOW)
    assert (c["n_opt"], c["n_class"]) == (3, 3)
    assert sorted(A.representative(k) for k in A.shift_classes("AT", "TA", A.optimal_alignments("AT", "TA"))) == ["D=I", "I=D", "XX"]
    c = A.classify("AA", "AAAA", window=A.WINDOW)
    assert (c["n_opt"], c["n_class"], c["n_class_window"]) == (6, 1, 1)
    spec = (root / "analysis/results/ALIGNMENT_SPEC.md").read_text(encoding="utf-8")
    assert "D=I|I=D|XX" in spec and "II==" in spec and "shorter than 58 bases the window" not in spec
    txt = (root / "analysis/results/alignment_nomerge_sensitivity_round25.txt").read_text(encoding="utf-8")
    assert "[2000, 949, 1943, 1925, 18]" in txt and "[2000, 990, 1952, 1937, 15]" in txt and "changes without merge moves: 19" in txt


def test_left_and_right_moves_each_give_a_valid_alignment_of_the_same_cost():
    """GPT, round 25 (test list for track_b_01_align): the left move and the right move are checked separately."""
    import itertools
    from analysis import alignment_signature as A
    moves = {-1: 0, 1: 0}
    for L in (3, 4):
        for ref in map("".join, itertools.product("AC", repeat=L)):
            for m in range(max(1, L - 2), L + 3):
                for read in map("".join, itertools.product("AC", repeat=m)):
                    alns = set(A.optimal_alignments(ref, read))
                    for o in alns:
                        for run in A._runs(o):
                            for d in (-1, 1):
                                n = A._shift(ref, read, o, run, d)
                                if n is not None:
                                    moves[d] += 1
                                    assert n in alns and A.cost_of(n) == A.cost_of(o) and A.replay(ref, read, n)
    assert moves[-1] > 500 and moves[1] > 500


def test_deletion_is_in_the_window_when_the_deleted_bases_overlap_it():
    """GPT round 27: deleting two bases of the GGGG run at the window start is represented at index 12."""
    from analysis import alignment_signature as A
    from analysis.track_a_authors_filter import CORRECT
    for ref in CORRECT.values():
        read = ref[:13] + ref[15:]
        rep = A.events(ref, read, A.representative(A.optimal_alignments(ref, read)))
        assert rep == (("D", 12, "GG"),)                      # starts before the window
        assert A.window_events(rep) == rep                    # but base 13 is deleted: a window event
        r = A.window_boundary(ref, read)
        assert r["touch_all"] and r["boundary_sensitive"] and (r["w_min"], r["w_max"]) == (1, 2)


def test_window_weight_against_a_column_walk_and_substitutions_are_fixed_within_a_class():
    import itertools
    import random
    from analysis import alignment_signature as A
    lo, hi = window = (2, 5)

    def by_columns(ops):
        i = w = 0
        for ch in ops:
            if ch == "I":
                w += lo <= i <= hi
                continue
            if ch in "XD":
                w += lo <= i < hi
            i += 1
        return w

    rng = random.Random(1)
    refs = ["".join(p) for p in itertools.product("AC", repeat=6)]
    sensitive = 0
    for ref in refs:
        for _ in range(40):
            read = "".join(rng.choice("AC") for _ in range(rng.randint(4, 8)))
            if A.optimum(ref, read)[1] > 64:
                continue
            alns = A.optimal_alignments(ref, read)
            for o in alns:
                assert A.window_weight(A.events(ref, read, o), window) == by_columns(o)
            for c in A.shift_classes(ref, read, alns):
                assert len({tuple(e for e in A.events(ref, read, o) if e[0] == "X") for o in c}) == 1
            r = A.window_boundary(ref, read, window=window)
            sensitive += r["boundary_sensitive"]
            assert r["touch_any"] == (max(map(by_columns, alns)) > 0)
            assert r["touch_all"] == (min(map(by_columns, alns)) > 0)
    assert sensitive > 0


def test_boundary_report_and_vector_files_have_the_fixed_hashes():
    import hashlib
    from analysis import alignment_signature as A
    d = Path(__file__).resolve().parents[1] / "analysis/results"
    vec = A.read_vectors(d / "alignment_test_vectors.tsv")
    out = A.run_boundary(vec)
    assert out == (d / "alignment_test_vectors.boundary_output.tsv").read_text(encoding="utf-8")
    fixed = {"alignment_test_vectors.tsv": "79e4c3005e029002be80174457d5c72b04e693812d6a0622a7450d064bf44f2f",
             "alignment_test_vectors.reference_output.tsv": "cbf92fd9ecb9bd021e84aaa32765fc79fda7fabb1a7f85bc6d17da66d9cbc09c",
             "alignment_test_vectors.boundary_output.tsv": "164b9ada0c63c881c4eac7562fb2f4c13d3616f47800cb6b4919bfca37c00e16"}
    for name, digest in fixed.items():
        assert hashlib.sha256((d / name).read_bytes()).hexdigest() == digest, name
    assert (d / "alignment_test_vectors.boundary_output.sha256").read_text().split()[0] == fixed["alignment_test_vectors.boundary_output.tsv"]


def test_output_never_overwrites_input_and_a_failed_run_keeps_the_old_output(tmp_path):
    from analysis import alignment_signature as A
    head = "id\treference\tread\n"
    good = tmp_path / "in.tsv"
    good.write_bytes((head + "a b\tAC\tCA\nA B\tAA\tAAAA\n a b\tAC\tAC\n").encode())
    assert [v[0] for v in A.read_vectors(good)] == ["a b", "A B", " a b"]       # no trimming, no case folding
    link = tmp_path / "link.tsv"
    link.symlink_to(good)
    before = good.read_bytes()
    for target in (good, link):
        with pytest.raises(ValueError, match="input file"):
            A.write_report(good, target, A.run_vectors)
    assert good.read_bytes() == before
    out = tmp_path / "out.tsv"
    out.write_text("old", encoding="utf-8")
    for name, data, line in (("bom", b"\xef\xbb\xbf" + head.encode(), 1), ("latin1", head.encode() + b"\xe9\tAC\tAC\n", 2)):
        bad = tmp_path / f"{name}.tsv"
        bad.write_bytes(data)
        with pytest.raises(ValueError, match=f"line {line}:"):
            A.write_report(bad, out, A.run_vectors)

    def fails(_):
        raise RuntimeError("stopped while computing")

    with pytest.raises(RuntimeError):
        A.write_report(good, out, fails)
    assert out.read_text(encoding="utf-8") == "old"
    n, text = A.write_report(good, out, A.run_vectors)
    assert n == 3 and out.read_text(encoding="utf-8") == text
    assert not list(tmp_path.glob("*.tmp"))


# ---- round 28: items of the freeze checklist (analysis/results/FREEZE_CHECKLIST.md) ----
def test_window_rule_at_the_exact_edges():
    from analysis import alignment_signature as A
    from analysis.track_a_authors_filter import CORRECT
    weight = {("I", 12, "A"): 0, ("I", 13, "A"): 1, ("I", 58, "A"): 1, ("I", 59, "A"): 0,
              ("D", 11, "AA"): 0, ("D", 12, "A"): 0, ("D", 13, "A"): 1, ("D", 57, "AC"): 1, ("D", 58, "A"): 0,
              ("X", 12, "A"): 0, ("X", 13, "A"): 1, ("X", 57, "A"): 1, ("X", 58, "A"): 0}
    for event, w in weight.items():
        assert A.window_weight((event,)) == w, event
        assert A.window_events((event,)) == ((event,) if w else ()), event
    for ref in CORRECT.values():
        for place in (13, 58):                              # a base unlike both neighbours: one alignment only
            b = next(x for x in "ACGT" if x not in (ref[place - 1], ref[place]))
            r = A.window_boundary(ref, ref[:place] + b + ref[place:])
            assert r["touch_all"] and (r["w_min"], r["w_max"]) == (1, 1)


def test_insertion_and_deletion_in_one_read():
    from analysis import alignment_signature as A
    from analysis.track_a_authors_filter import CORRECT
    for ref in CORRECT.values():
        b = next(x for x in "ACGT" if x not in (ref[19], ref[20]))
        read = ref[:20] + b + ref[20:40] + ref[41:]        # insertion at place 20, deletion of ref[40]; still 74 nt
        alns = A.optimal_alignments(ref, read)
        assert len(read) == 74 and all("I" in o and "D" in o for o in alns) and A.cost_of(alns[0]) == 2
        assert len(A.shift_classes(ref, read, alns)) == 1
        r = A.window_boundary(ref, read)
        assert (r["w_min"], r["w_max"]) == (2, 2)


def test_what_is_fixed_within_a_class_and_what_the_boundary_flag_means():
    """Exhaustive on short strings: substituted columns and the totals of inserted and deleted bases are the same in
    every alignment of a class; the boundary flag is true exactly when one class holds two window weights, never
    because two different classes differ."""
    import itertools
    from analysis import alignment_signature as A
    window = (1, 3)
    only_between = flagged = 0
    reads = [q for m in (3, 4, 5) for q in map("".join, itertools.product("ACG", repeat=m))]
    for ref in map("".join, itertools.product("ACG", repeat=4)):
        for read in reads:
            alns = A.optimal_alignments(ref, read)
            per_class = []
            for c in A.shift_classes(ref, read, alns):
                ev = [A.events(ref, read, o) for o in c]
                assert len({tuple(e for e in v if e[0] == "X") for v in ev}) == 1
                assert len({tuple(sum(len(e[2]) for e in v if e[0] == t) for t in "ID") for v in ev}) == 1
                per_class.append({A.window_weight(v, window) for v in ev})
            r = A.window_boundary(ref, read, window=window)
            assert r["boundary_sensitive"] == any(len(s) > 1 for s in per_class)
            flagged += r["boundary_sensitive"]
            only_between += r["w_min"] != r["w_max"] and not r["boundary_sensitive"]
    assert flagged > 0 and only_between > 0


def test_window_deletion_bounds_and_what_the_boundary_report_does_not_show():
    """GPT round 28: a deleted base of a run stays inside the window in every alignment but changes its column."""
    from analysis import alignment_signature as A
    from analysis.track_a_authors_filter import CORRECT
    lo, hi = A.WINDOW
    for ref in CORRECT.values():
        i = next(i for i in range(lo + 1, hi - 3)
                 if ref[i] == ref[i + 1] and ref[i - 1] != ref[i] and ref[i + 2] != ref[i])
        read = ref[:i] + ref[i + 1:]
        any_, all_ = A.window_deletions(ref, read)
        assert any_ == {i - lo, i + 1 - lo} and all_ == frozenset()
        r = A.window_boundary(ref, read)
        assert not r["boundary_sensitive"] and (r["w_min"], r["w_max"]) == (1, 1)
        j = next(j for j in range(lo + 1, hi - 1) if ref[j] not in (ref[j - 1], ref[j + 1]))
        assert A.window_deletions(ref, ref[:j] + ref[j + 1:]) == ({j - lo}, {j - lo})
    assert A.window_deletions("AAAAACCC", "ACACCAAA") is None                    # 65 optima


def test_overflow_rows_have_every_result_field_empty():
    d = Path(__file__).resolve().parents[1] / "analysis/results"
    for name, fields, flag, tail in (("alignment_test_vectors.reference_output.tsv", 9, 2, 6),
                                     ("alignment_test_vectors.boundary_output.tsv", 10, 1, 8)):
        rows = [x.split("\t") for x in (d / name).read_text(encoding="utf-8").splitlines()[1:]]
        over = [r for r in rows if r[flag] == "1"]
        assert len(over) == 2 and all(len(r) == fields and r[-tail:] == [""] * tail for r in over)


def test_the_result_files_describe_the_same_synthetic_reads():
    """Round 28 (X-60): the round-27 boundary file came from other plus reads than C-132. The one-class counts of the
    four stored runs must agree, and the generator itself is fixed by a hash."""
    import ast
    import hashlib
    from analysis import alignment_signature as A
    d = Path(__file__).resolve().parents[1] / "analysis/results"

    def one_class(name, column):
        out = {}
        for line in (d / name).read_text(encoding="utf-8").splitlines():
            if line.startswith(("minus reference", "plus reference")):
                rows = ast.literal_eval("{" + line.split(": {", 1)[1])
                out[line.split()[0]] = {k: v[column] for k, v in rows.items()}
        assert set(out) == {"minus", "plus"}
        return out

    tally = one_class("alignment_tally_round24.txt", 3)
    assert tally["plus"]["two random edits"] == 1952
    assert one_class("alignment_nomerge_sensitivity_round25.txt", 2) == tally
    assert one_class("alignment_boundary_round28.txt", 0) == tally
    assert one_class("alignment_s2_invariance_round28.txt", 0) == tally
    reads = "\n".join(f"{name}\t{kind}\t{read}" for name, _, edits in A.c132_reads() for read, kind in edits)
    assert hashlib.sha256(reads.encode()).hexdigest() == "5a27e6061f0a751144b107c69e85b352e78abbe417801dbe81b7e0debe699d18"


def test_exact_null_on_several_fully_enumerable_cases():
    """Freeze precondition 3: expectations, variances, pair-inclusion probabilities and the exact sampler against
    full enumeration, also with a block whose positions never have an error (rates at the clip floor)."""
    import itertools
    import math
    from analysis import within_triplet_test as W
    rng = np.random.default_rng(5)
    floor = W.position_weights(np.zeros((4, 3), bool))[0]
    cases = [
        ([[0, 1, 2], [3, 4, 5]], np.array([0.05, 0.4, 0.2, 0.7, 0.1, 0.3]), [2, 3, 4, 6]),
        ([[0, 1, 2], [3, 4, 5], [6, 7, 8]], np.array([0.3, 0.2, 0.5, floor, floor, floor, 0.1, 0.6, 0.25]), [2, 3, 4]),
        (W.make_blocks(10), rng.uniform(0.02, 0.8, 10), [1, 2, 3, 5]),
        (W.make_blocks(11, shift=1), rng.uniform(0.02, 0.8, 11), [2, 4]),
    ]
    N = 200000
    for blocks, w, ks in cases:
        P, kmax = len(w), max(ks)
        Ek, Vk = W.block_pair_moments(w, blocks, kmax)
        pi = W.pair_inclusion_probabilities(w, kmax)
        X = np.zeros((len(ks), P), bool)
        for r, k in enumerate(ks):
            X[r, :k] = True
        cross = np.zeros((len(blocks), len(blocks)))
        for r, k in enumerate(ks):
            subs = list(itertools.combinations(range(P), k))
            pr = np.array([np.prod(w[list(s)]) for s in subs])
            pr /= pr.sum()
            t = np.array([sum(math.comb(len(set(b) & set(s)), 2) for b in blocks) for s in subs])
            assert Ek[k] == pytest.approx((pr * t).sum(), abs=1e-12)
            assert Vk[k] == pytest.approx((pr * t ** 2).sum() - (pr * t).sum() ** 2, abs=1e-12)
            for i, j in itertools.combinations(range(P), 2):
                assert pi[k, i, j] == pytest.approx(sum(p for s, p in zip(subs, pr) if i in s and j in s), abs=1e-12)
            for s, p in zip(subs, pr):
                c = [len(set(b) & set(s)) for b in blocks]
                cross += p * np.outer(c, c)
            S = W.sample_conditional_bernoulli(w, np.full(N, k), np.random.default_rng(100 + r))
            assert (S.sum(axis=1) == k).all()
            code = S @ (1 << np.arange(P))
            freq = np.bincount(code, minlength=1 << P)[[sum(1 << j for j in s) for s in subs]] / N
            assert freq.sum() == pytest.approx(1.0)
            assert (np.abs(freq - pr) <= 5 * np.sqrt(pr * (1 - pr) / N) + 1 / N).all()
        np.fill_diagonal(cross, 0.0)
        assert np.abs(W.cross_block_ratios(X, blocks, w)["expected"] - cross).max() < 1e-10


def test_data_with_every_error_in_one_block():
    """Freeze precondition 3: the fitted rates explain such data completely, so there is no excess and no cross pair."""
    from analysis import within_triplet_test as W
    blocks = W.make_blocks(9)
    X = np.zeros((30, 9), bool)
    X[:10, [0, 1]] = True
    X[10:20, [1, 2]] = True
    X[20:, [0, 1, 2]] = True
    t = W.conditional_pair_test(X, blocks)
    assert t["observed"] == 50 and t["ratio"] == pytest.approx(1.0, abs=1e-3)
    res = W.cross_block_ratios(X, blocks)
    assert res["observed"].sum() == 0 and res["expected"].max() < 1e-2
    spread = W.cross_spread(X, blocks)
    assert spread["n_pairs"] == 3 and spread["n_zero_O"] + spread["n_zero_E"] == 3
    assert not spread["D"] > 1e-2                                   # zero up to the clip floor, or not defined
    null = W.cross_structure(X, blocks, B=20, seed=1)
    assert null["estimable"] and null["n_zero_O"] + null["n_zero_E"] == 3


def test_holdout_vectors_are_fixed_by_the_other_program_file(tmp_path):
    from analysis import alignment_holdout as H
    from analysis import alignment_signature as A
    other = tmp_path / "other.py"
    other.write_text("raise SystemExit('this file must never be run')\n", encoding="utf-8")
    H.main([str(other), str(tmp_path / "a")])
    H.main([str(other), str(tmp_path / "b")])
    names = ("holdout_vectors.tsv", "holdout_reference_output.tsv", "holdout_boundary_output.tsv", "holdout_seed.txt")
    assert all((tmp_path / "a" / n).read_bytes() == (tmp_path / "b" / n).read_bytes() for n in names)
    vec = A.read_vectors(tmp_path / "a/holdout_vectors.tsv")                  # obeys the input contract
    assert len(vec) == 400
    rows = [x.split("\t") for x in (tmp_path / "a/holdout_boundary_output.tsv").read_text().splitlines()[1:]]
    assert any(r[1] == "1" for r in rows) and any(r[1] == "0" and r[-1] == "1" for r in rows)     # overflow and flag occur
    other.write_text("raise SystemExit('this file must never be run.')\n", encoding="utf-8")
    H.main([str(other), str(tmp_path / "c")])
    assert (tmp_path / "c/holdout_vectors.tsv").read_bytes() != (tmp_path / "a/holdout_vectors.tsv").read_bytes()
    with pytest.raises(FileExistsError):
        H.main([str(other), str(tmp_path / "c")])


def test_gpt_boundary_program_reproduces_the_holdout_and_public_outputs(tmp_path):
    """Round 29 (ledger C-170): GPT's own section-9 program, unchanged, on the 200 public vectors and on 400 vectors
    fixed by the sha256 of that program."""
    import hashlib
    import subprocess
    import sys
    from analysis import alignment_holdout as H
    from analysis import alignment_signature as A
    root = Path(__file__).resolve().parents[1]
    folder = root / "rounds/raw/round28_gpt_files"
    program = folder / "round28_boundary_report_independent.py"
    seed = hashlib.sha256(program.read_bytes()).hexdigest()
    assert seed == "f6f94a201577157dc33e1b2ddadeb336643bc335607666fc654f285f0ae04ee2"
    vectors = H.vectors(seed, 400)
    stored = folder / "holdout/holdout_vectors.tsv"
    assert stored.read_text(encoding="utf-8") == "id\treference\tread\n" + "".join(f"{i}\t{r}\t{q}\n" for i, r, q in vectors)
    assert A.run_boundary(vectors) == (folder / "holdout/holdout_boundary_output.tsv").read_text(encoding="utf-8")
    assert (folder / "holdout/gpt_boundary_output.tsv").read_bytes() == (folder / "holdout/holdout_boundary_output.tsv").read_bytes()
    public = root / "analysis/results"
    for number, (given, expected) in enumerate((
            (stored, folder / "holdout/holdout_boundary_output.tsv"),
            (public / "alignment_test_vectors.tsv", public / "alignment_test_vectors.boundary_output.tsv"))):
        out = tmp_path / f"{number}.tsv"
        run = subprocess.run([sys.executable, "-I", str(program), str(given), str(out)], capture_output=True, text=True,
                             cwd=tmp_path, timeout=600)
        assert run.returncode == 0, run.stderr
        assert out.read_bytes() == expected.read_bytes()


def test_vectorised_pair_probabilities_equal_the_pair_by_pair_recursion():
    """Round 30: pair_inclusion_probabilities treats all pairs at once. The version before it, one pair at a time with
    the two weights deleted, is written out here and must give the same numbers, bit for bit."""
    from analysis import within_triplet_test as W
    rng = np.random.default_rng(30)
    for P, kmax in ((45, 0), (45, 1), (45, 2), (45, 7), (45, 45), (39, 20), (6, 3)):
        w = rng.gamma(2.0, 0.01, size=P)
        ek = W.elementary_symmetric(w, kmax)
        expected = np.zeros((kmax + 1, P, P))
        for i in range(P):
            for j in range(i + 1, P):
                er = W.elementary_symmetric(np.delete(w, [i, j]), max(kmax - 2, 0))
                for k in range(2, kmax + 1):
                    if ek[k] > 0:
                        expected[k, i, j] = expected[k, j, i] = w[i] * w[j] * er[k - 2] / ek[k]
        assert np.array_equal(W.pair_inclusion_probabilities(w, kmax), expected), (P, kmax)
