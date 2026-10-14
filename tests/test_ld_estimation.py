"""
pytest tests for estimation reaction values
based on the 'local dependence' method
"""
import json
import pathlib
import numpy as np
import pandas as pd
import pytest
import networkx as nx
from scipy.stats import ks_2samp
from sklearn.linear_model import LinearRegression
from pymantra.network.ld_estimation import (
    _nll, _explained_variance, _compute_model, _cooks_distance,
    per_sample_ld_estimation)


def sim_data(n=100, m=10):
    x = np.array([np.random.normal(size=n) for i in range(m)]).T
    y = (x + np.random.normal(size=m)) * np.abs(np.random.normal())
    return x, y


X, Y = sim_data()


def test_nll():
    lr = LinearRegression()
    lr.fit(X, Y)
    nll = _nll(X, Y, lr.predict(X))
    print(nll)


def test_model_computation():
    _compute_model(X, Y, _explained_variance)


class TestLDEstimation:
    base_path = pathlib.Path(__file__).parent.absolute()
    test_data = base_path / 'test_data'

    node_file = open(test_data / 'test_metabolite_nodes.json', 'r')
    nodes = json.load(node_file)

    edge_file = open(test_data / 'test_metabolite_edges.json', 'r')
    edges = json.load(edge_file)

    graph = nx.DiGraph()
    for node, data in nodes.items():
        graph.add_node(node, **data)
    for edge, data in edges.items():
        src, tgt = edge.split("__")
        graph.add_edge(src, tgt, **data)

    metabolites = pd.read_csv(test_data / 'test_metabolite_data.csv')
    sample_groups = pd.Series(
        np.random.randint(0, 2, size=metabolites.shape[0]),
        dtype=str
    )
    sample_groups.index = metabolites.index

    def test_ld_estimation(self):
        # NOTE: currently disabled, since we do not use this function
        # linear models from simulated data and network
        # res = ld_estimation(self.graph, self.metabolites)
        # print(res)
        pass

    def test_per_sample_ld_estimation(self):
        for expl_var in [False, True]:
            for as_pval in [False, True]:
                _, _, scaled_res = per_sample_ld_estimation(
                    self.graph, self.metabolites, self.sample_groups,
                    control_group="0", compute_expl_var=expl_var,
                    var_as_pval=as_pval
                )
        print(scaled_res)

    def test_parallel_per_sample_ld_estimation(self):
        for expl_var in [False, True]:
            for as_pval in [False, True]:
                models, case_res, scaled_res = per_sample_ld_estimation(
                    self.graph, self.metabolites, self.sample_groups,
                    control_group="0", n_threads=2, compute_expl_var=expl_var,
                    var_as_pval=as_pval
                )


def test_refit_on_case_labels():
    """Sample labels are kept when models are refitted on the case group,
    with and without `cross_fit`"""
    rng = np.random.default_rng(0)
    graph = nx.DiGraph()
    for node, ntype in [("S", "metabolite"), ("P", "metabolite"),
                        ("R", "reaction")]:
        graph.add_node(node, node_type=ntype)
    graph.add_edge("S", "R")
    graph.add_edge("R", "P")

    n = 60
    groups = pd.Series(["Control"] * n + ["Case"] * n,
                       index=[f"s{i}" for i in range(2 * n)])
    s = rng.normal(size=2 * n)
    # products follow substrates in cases only, so the control model fails
    # the R2 filter and is refitted on the case group
    p = np.where(groups == "Case", s, 0) + rng.normal(scale=.3, size=2 * n)
    data = pd.DataFrame({"S": s, "P": p}, index=groups.index)

    def run(**kwargs):
        return per_sample_ld_estimation(
            graph, data, groups, control_group="Control",
            recompute_non_passing=True, **kwargs)[2]["R"]

    default, cross_fit = run(), run(cross_fit=5)
    assert default.index.equals(cross_fit.index)
    # refitted model: fitted (case) samples must keep the case labels, so
    # the case residuals are the well-predicted, high explained-variance ones
    for res in (default, cross_fit):
        assert res[groups == "Case"].mean() > res[groups == "Control"].mean()


def test_group_blind_filter():
    """The R2 filter uses all samples, not the control model"""
    rng = np.random.default_rng(0)
    graph = nx.DiGraph()
    for i in (1, 2):
        graph.add_node(f"S{i}", node_type="metabolite")
        graph.add_node(f"P{i}", node_type="metabolite")
        graph.add_node(f"R{i}", node_type="reaction")
        graph.add_edge(f"S{i}", f"R{i}")
        graph.add_edge(f"R{i}", f"P{i}")

    n_ctr, n_case = 30, 90
    groups = pd.Series(["Control"] * n_ctr + ["Case"] * n_case,
                       index=[f"s{i}" for i in range(n_ctr + n_case)])
    case = (groups == "Case").to_numpy()
    s1, s2 = rng.normal(size=(2, groups.size))
    data = pd.DataFrame({
        # R1: coupled in cases only -> fails the control R2, passes pooled
        "S1": s1, "P1": np.where(case, s1, 0) + rng.normal(
            scale=.3, size=groups.size),
        # R2: coupled in neither group -> fails both
        "S2": s2, "P2": rng.normal(size=groups.size),
    }, index=groups.index)

    def tested(**kwargs):
        return set(per_sample_ld_estimation(
            graph, data, groups, control_group="Control", **kwargs)[2])

    assert tested() == set()
    assert tested(group_blind_filter=True) == {"R1"}


# the default F-based Cook's threshold hardly flags anything at n = 300
@pytest.mark.parametrize("outlier_threshold", [False, 4 / 300])
def test_null_summaries_same_distribution(outlier_threshold):
    """Under the null, in-sample control and case residual summaries are
    computed the same way, so they share one distribution, also when
    control outliers are left out of the fit"""
    rng = np.random.default_rng(0)
    graph = nx.DiGraph()
    graph.add_node("R", node_type="reaction")
    graph.add_edge("S", "R")
    products = ["P1", "P2", "P3"]
    for node in ["S"] + products:
        graph.add_node(node, node_type="metabolite")
    for prod in products:
        graph.add_edge("R", prod)

    # several products and a moderate fit: there the order of the summary
    # arguments matters (TSS of observed vs predicted values)
    n = 300
    groups = pd.Series(["Control"] * n + ["Case"] * n,
                       index=[f"s{i}" for i in range(2 * n)])
    s = rng.normal(size=2 * n)
    data = pd.DataFrame(
        {"S": s, **{prod: s + rng.normal(size=2 * n) for prod in products}},
        index=groups.index)
    # gross outliers in both groups, so the Cook's filter flags some
    data.loc[rng.random(2 * n) < .05, "P1"] += 8

    models, case_res, _ = per_sample_ld_estimation(
        graph, data, groups, control_group="Control", r2_threshold=-np.inf,
        outlier_threshold=outlier_threshold)
    if outlier_threshold:
        assert models["R"].outlier_samples
    assert not np.isnan(models["R"].model_fit).any()
    assert ks_2samp(models["R"].model_fit, case_res["R"]).pvalue > .01


def test_cooks_distance_matches_statsmodels():
    """Textbook Cook's distance: intercept in leverage and degrees of
    freedom"""
    import statsmodels.api as sm
    rng = np.random.default_rng(0)
    x = rng.normal(loc=3, size=(40, 2))
    y = x @ [1., -.5] + rng.normal(size=40)
    fit = sm.OLS(y, sm.add_constant(x)).fit()
    dist, n_params, df = _cooks_distance(y, fit.fittedvalues, x)
    assert (n_params, df) == (3, 37)
    np.testing.assert_allclose(
        dist, fit.get_influence().cooks_distance[0])
