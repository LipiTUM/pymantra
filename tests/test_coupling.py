"""Label-free coupling scores and their use in compute_reaction_estimates"""
import warnings

import networkx as nx
import numpy as np
import pandas as pd
import pytest
from scipy.stats import ranksums

from pymantra import compute_reaction_estimates
from pymantra.network.coupling import coupling_scores


def _pair(n=300, seed=0):
    rng = np.random.default_rng(seed)
    s = rng.normal(size=n)
    return pd.DataFrame({"S": s, "P": s + rng.normal(size=n)})


def test_correlation_is_lioness():
    """LIONESS for Pearson correlation: N w_all - (N - 1) w_-i"""
    data = _pair()
    n = len(data)
    lioness = np.array([
        n * data.corr().iloc[0, 1] - (n - 1) * data.drop(i).corr().iloc[0, 1]
        for i in data.index])
    cpl, _ = coupling_scores(data, {"R": (["S"], ["P"])})
    assert np.abs(cpl["R"].to_numpy() - lioness).max() < .2


@pytest.mark.parametrize("statistic", ["correlation", "covariance"])
def test_orientation_and_sign(statistic):
    """Swapping S and P keeps the coupling and flips the shift; a negatively
    coupled pair gets the same coupling as the positive one"""
    data = _pair()
    fwd = coupling_scores(data, {"R": (["S"], ["P"])}, statistic)
    rev = coupling_scores(data, {"R": (["P"], ["S"])}, statistic)
    assert np.allclose(fwd[0], rev[0])
    assert np.allclose(fwd[1], -rev[1])
    neg = coupling_scores(data.assign(P=-data["P"]), {"R": (["S"], ["P"])},
                          statistic)
    assert np.allclose(fwd[0], neg[0])


def test_shift_survives_negative_pooled_correlation():
    """A large opposite-direction change (substrate up, product down)
    makes the pooled correlation negative; the shift score keeps the
    group difference instead of cancelling it"""
    rng = np.random.default_rng(2)
    data = _pair(n=200, seed=2)
    case = rng.permutation(200) < 100
    data.loc[case, "S"] += 3
    data.loc[case, "P"] -= 3
    assert data.corr().iloc[0, 1] < 0
    _, shift = coupling_scores(data, {"R": (["S"], ["P"])})
    assert ranksums(shift.loc[~case, "R"], shift.loc[case, "R"]).pvalue < 1e-10


def _graph(m):
    graph = nx.DiGraph()
    for i in range(m):
        graph.add_node(f"S{i}", node_type="metabolite")
        graph.add_node(f"P{i}", node_type="metabolite")
        graph.add_node(f"R{i}", node_type="reaction")
        graph.add_edge(f"S{i}", f"R{i}")
        graph.add_edge(f"R{i}", f"P{i}")
    return graph


def test_null_calibration():
    """Coupling and shift scores never see the labels: rank-sum tests on
    them hold the nominal level under the null"""
    rng = np.random.default_rng(1)
    m, n = 20, 60
    graph = _graph(m)
    pvals = []
    for _ in range(50):
        s = rng.normal(size=(n, m))
        data = pd.DataFrame(
            np.hstack((s, s + rng.normal(size=(n, m)))),
            columns=[f"S{i}" for i in range(m)] + [f"P{i}" for i in range(m)])
        case = rng.permutation(n) < n // 3
        for score in ("coupling", "shift"):
            res = compute_reaction_estimates(graph, data, score=score)
            pvals += [ranksums(res.loc[~case, c], res.loc[case, c]).pvalue
                      for c in res]
    assert .03 < np.mean(np.array(pvals) < .05) < .07


def test_compute_reaction_estimates_arguments():
    graph = _graph(2)
    data = pd.DataFrame(np.random.default_rng(0).normal(size=(40, 4)),
                        columns=["S0", "S1", "P0", "P1"])
    groups = pd.Series(["Control", "Case"] * 20, index=data.index)

    with warnings.catch_warnings():
        warnings.simplefilter("error")
        res = compute_reaction_estimates(graph, data)
    assert list(res.columns) == ["R0", "R1"] and res.shape[0] == 40

    with pytest.warns(UserWarning, match="sample_groups"):
        compute_reaction_estimates(graph, data, groups)
    for kwargs in ({"r2_threshold": .5}, {"control_group": "Control"},
                   {"return_all": True}):
        with pytest.raises(ValueError, match="linear-model"):
            compute_reaction_estimates(graph, data, **kwargs)
    with pytest.raises(ValueError):
        compute_reaction_estimates(graph, data, score="foo")

    with pytest.warns(DeprecationWarning, match="expl_var"):
        legacy = compute_reaction_estimates(
            graph, data, groups, statistic="expl_var", r2_threshold=-np.inf)
    assert legacy.shape == (40, 2)
    with pytest.warns(DeprecationWarning, match="residual_summary"):
        compute_reaction_estimates(
            graph, data, groups, residual_summary="norm", r2_threshold=-np.inf)
