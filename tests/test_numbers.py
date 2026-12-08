import math
import numpy as np
import pytest
from analysis import eigen_threshold as E, poisson_loading as P, triplet_cluster_fit as T, price_check as PC
from analysis import multilevel_sim as M, qt45_error_models as Q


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
