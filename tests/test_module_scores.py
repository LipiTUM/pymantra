"""BUM node scores, size null and the summed local search objective"""
import networkx as nx
import numpy as np
import pandas as pd
import pytest

from pymantra.network import (
    MetaboliteLocalSearch, degree_preserving_rewiring, module_significance)
from pymantra.network.significance import _empirical_pvalue
from pymantra.network.enrichment.module_scores import (
    bum_fit, bum_scores, size_null)


def test_bum_scores():
    rng = np.random.default_rng(0)
    null = dict(enumerate(rng.uniform(size=500)))
    assert max(bum_scores(null).values()) <= 0
    signal = {**null, **{f"s{i}": 1e-8 * rng.uniform() for i in range(20)}}
    lam, a = bum_fit(np.array(list(signal.values())))
    assert lam < 1 and a < 1
    scores = bum_scores(signal)
    assert all(scores[f"s{i}"] > 0 for i in range(20))
    assert np.mean([scores[i] < 0 for i in range(500)]) > .95


def test_bum_scores_fixed_params():
    rng = np.random.default_rng(0)
    pvals = dict(enumerate(np.r_[rng.uniform(size=200),
                                 1e-6 * rng.uniform(size=20)]))
    fit = bum_fit(np.array(list(pvals.values())))
    assert bum_scores(pvals, params=fit) == bum_scores(pvals)
    # another fit only moves the zero point (tau) and the common scale
    other = bum_scores(pvals, params=(.9, .3))
    order = sorted(pvals, key=pvals.get)
    assert [other[n] for n in order] == sorted(other.values(), reverse=True)


def test_size_null():
    graph = nx.path_graph(10)
    mean, sd = size_null(graph, {n: 1. for n in graph}, 12, n_samples=200)
    assert len(mean) == 13
    assert np.allclose(mean[1:11], np.arange(1, 11))
    # sizes beyond the component carry the largest size forward
    assert mean[12] == mean[10]


def _lattice_search(shift, planted, **kwargs):
    rng = np.random.default_rng(1)
    lattice = nx.convert_node_labels_to_integers(nx.grid_2d_graph(8, 8))
    graph = nx.Graph()
    for node in lattice:
        values = rng.normal(size=60)
        values[30:] += shift if node in planted else 0.
        graph.add_node(f"R{node}", node_type="reaction", vec_group_data={
            "0": values[:30].tolist(), "1": values[30:].tolist()})
    graph.add_edges_from((f"R{u}", f"R{v}", {"edge_type": "REACTION_REACTION"})
                         for u, v in lattice.edges)
    np.random.seed(0)
    lso = MetaboliteLocalSearch(
        graph, temp=10., delta_min=1e-4, l_min=5, l_max=None, max_iter=40,
        objective_function="bum", is_reaction_graph=True, **kwargs)
    lso.run_local_search(groups=("0", "1"), min_comp_size=10)
    return lso, {f"R{n}" for n in planted}


@pytest.mark.parametrize("size_calibration", [True, False])
def test_bum_search_recovers_module(size_calibration):
    # connected 8-node block of the lattice
    planted = {0, 1, 2, 3, 8, 9, 10, 11}
    lso, planted = _lattice_search(2., planted,
                                   size_calibration=size_calibration)
    found = set(lso.solution[0].subgraph)
    assert len(found & planted) / len(found | planted) >= .75


def test_bum_search_given_fit_and_scores():
    planted = {0, 1, 2, 3, 8, 9, 10, 11}
    lso, _ = _lattice_search(0., planted, bum_params=(.8, .4))
    assert lso.bum_params == (.8, .4)
    # given node scores are used as they are, regardless of the data
    scores = {f"R{n}": 1. if n in planted else -1. for n in range(64)}
    lso, planted = _lattice_search(0., planted, node_scores=scores)
    assert lso.node_scores == scores and lso.bum_params is None
    assert set(lso.solution[0].subgraph) == planted


def test_set_objectives_unknown_node():
    lso, _ = _lattice_search(0., set())
    with pytest.raises(ValueError):
        lso.lso.set_objectives({"not a node": 1.})


def _metabolite_graph(n=12):
    graph = nx.DiGraph()
    for i in range(n):
        graph.add_node(f"M{i}", node_type="metabolite")
    for i in range(n - 1):
        graph.add_node(f"R{i}", node_type="reaction")
        graph.add_edge(f"M{i}", f"R{i}", edge_type="SUBSTRATE")
        graph.add_edge(f"R{i}", f"M{i + 1}", edge_type="PRODUCT")
    return graph


def test_rewiring_keeps_degrees():
    graph = _metabolite_graph()
    rewired = degree_preserving_rewiring(graph, seed=1)
    assert dict(graph.in_degree) == dict(rewired.in_degree)
    assert dict(graph.out_degree) == dict(rewired.out_degree)


def test_module_significance():
    rng = np.random.default_rng(0)
    graph = _metabolite_graph()
    n = 40
    data = pd.DataFrame(rng.normal(size=(n, 12)),
                        columns=[f"M{i}" for i in range(12)])
    groups = pd.Series(["C"] * 20 + ["D"] * 20, index=data.index)
    res = module_significance(
        graph, data, groups, n_permutations=3, n_rewirings=2,
        n_score_permutations=2, l_min=3, max_iter=10, min_comp_size=5)
    assert res["module"] and np.isfinite(res["score"])
    assert res["fraction"] <= 1 and len(res["bum_params"]) == 2
    assert len(res["label_permutation"]["scores"]) == 3
    assert len(res["rewiring"]["scores"]) == 2
    assert len(res["score_permutation"]["fractions"]) == 2
    for null in ("label_permutation", "rewiring", "score_permutation"):
        assert 0 < res[null]["pvalue"] <= 1
        assert 0 < res[null]["fraction_pvalue"] <= 1


def test_module_significance_score():
    rng = np.random.default_rng(0)
    graph = _metabolite_graph()
    data = pd.DataFrame(rng.normal(size=(40, 12)),
                        columns=[f"M{i}" for i in range(12)])
    groups = pd.Series(["C"] * 20 + ["D"] * 20, index=data.index)
    kwargs = dict(n_permutations=0, n_rewirings=0, l_min=3, max_iter=10,
                  min_comp_size=5)
    coupling = module_significance(graph, data, groups, **kwargs)
    shift = module_significance(graph, data, groups, score="shift",
                                **kwargs)
    assert coupling["score"] != shift["score"]
    with pytest.raises(ValueError):
        module_significance(graph, data, groups, score="foo", **kwargs)


def test_empirical_pvalue_ties():
    null = np.array([-1e-11, -3e-11, -50., -80.])
    # degenerate observed sum ties with the degenerate nulls
    assert _empirical_pvalue(null, -2e-11) == 3 / 5
    assert _empirical_pvalue(null, 10.) == 1 / 5


_REPRO_SCRIPT = """
import json, warnings
import networkx as nx, numpy as np, pandas as pd
warnings.simplefilter("ignore")
from pymantra.network import module_significance
rng = np.random.default_rng(0)
graph = nx.DiGraph()
mets = [f"M{i}" for i in range(40)]
graph.add_nodes_from(mets, node_type="metabolite")
for i in range(60):
    sub, prod = rng.choice(40, size=2, replace=False)
    graph.add_node(f"R{i}", node_type="reaction")
    graph.add_edge(mets[sub], f"R{i}", edge_type="SUBSTRATE")
    graph.add_edge(f"R{i}", mets[prod], edge_type="PRODUCT")
data = pd.DataFrame(rng.normal(size=(60, 40)), columns=mets)
data.iloc[30:, :8] += 1.5
groups = pd.Series(["C"] * 30 + ["D"] * 30, index=data.index)
res = module_significance(graph, data, groups, n_permutations=1,
                          n_rewirings=1, min_comp_size=5, score="shift")
print(json.dumps([sorted(res["module"]), res["score"],
                  res["rewiring"]["scores"]]))
"""


def test_search_independent_of_hash_seed():
    # set iteration order of node names changes with PYTHONHASHSEED; the
    # search must not depend on it
    import os
    import subprocess
    import sys
    outs = {
        subprocess.run(
            [sys.executable, "-c", _REPRO_SCRIPT], capture_output=True,
            text=True, check=True,
            env={**os.environ, "PYTHONHASHSEED": str(seed)}
        ).stdout.strip().splitlines()[-1]
        for seed in range(4)
    }
    assert len(outs) == 1
