"""
pytest tests for the multi-omics/reaction association statistics
"""
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from pymantra.network.reaction_associations import (
    fisher_z_test, permutation_correlation_test, differential_correlation)


def sim_correlated_pair(n, r, seed):
    rng = np.random.default_rng(seed)
    x = rng.normal(size=n)
    y = r * x + np.sqrt(1 - r ** 2) * rng.normal(size=n)
    return x, y


def test_fisher_z_test_no_difference():
    x1, y1 = sim_correlated_pair(200, .6, 1)
    x2, y2 = sim_correlated_pair(200, .6, 2)
    r1 = spearmanr(x1, y1)[0]
    r2 = spearmanr(x2, y2)[0]
    pval = fisher_z_test(r1, x1.size, r2, x2.size)
    assert pval > .05


def test_fisher_z_test_matches_permutation():
    x1, y1 = sim_correlated_pair(300, .8, 1)
    x2, y2 = sim_correlated_pair(300, .1, 2)
    r1 = spearmanr(x1, y1)[0]
    r2 = spearmanr(x2, y2)[0]
    fisher_pval = fisher_z_test(r1, x1.size, r2, x2.size)
    perm_pval = permutation_correlation_test(x1, y1, x2, y2, n_perms=500)
    # both should agree there IS a difference for a clearly different pair
    assert fisher_pval < .05
    assert perm_pval < .05


def test_differential_correlation_fisher():
    n = 100
    groups = pd.Series(["A"] * n + ["B"] * n, index=range(2 * n))
    feature_a, res_a = sim_correlated_pair(n, .7, 3)
    feature_b, res_b = sim_correlated_pair(n, .0, 4)
    multiomics = pd.DataFrame(
        {"feat": np.concatenate([feature_a, feature_b])}, index=groups.index)
    residuals = pd.DataFrame(
        {"reaction": np.concatenate([res_a, res_b])}, index=groups.index)
    diff_r, diff_p = differential_correlation(
        residuals, groups, multiomics, comparison=("A", "B"))
    assert diff_p.loc["feat", "reaction"] < .05
    assert diff_r.loc["feat", "reaction"] > 0


def test_fisher_z_spearman_more_conservative():
    p_pearson = fisher_z_test(.6, 34, .2, 68)
    p_spearman = fisher_z_test(.6, 34, .2, 68, spearman=True)
    assert p_spearman > p_pearson


def test_fisher_z_test_perfect_correlation():
    with np.errstate(all="raise"):
        p = fisher_z_test(np.array([1., -1., 1.]), 30,
                          np.array([1., -1., .2]), 30)
    assert p[0] == p[1] == 1.
    assert 0 <= p[2] < 1e-6
