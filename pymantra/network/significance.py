"""Significance of local search modules against two nulls

- label permutation: is there any module? Group labels are permuted and
  the search is rerun. The reaction estimates are label-free, so only node
  p-values, node scores and the search are recomputed.
- degree-preserving rewiring: does the network topology matter? The
  metabolite-reaction graph is rewired keeping every node's number of
  substrate and product edges, estimates are recomputed on the rewired
  reactions and the search is rerun with the true labels.

- node score permutation (optional): does the topology concentrate the
  signal? The real data's node scores are shuffled across the reactions of
  the real graph and the search is rerun. Node scores are the same as
  observed, only their placement differs, so unlike rewiring it does not
  also ask whether real reactions carry more signal than random metabolite
  pairs.

All compare the module of the real data with the modules found under the
null (Reyna et al. 2018; Lazareva et al. 2021) and are reported
separately. Under rewiring the graphs differ in how much signal they hold,
so the module's `fraction` of the graph's positive node score is reported
as a second, signal-normalised statistic. The main test statistic is the
module's summed BUM node score (log-likelihood ratio, as in heinz), not
the size-calibrated z-score the
search maximises: the z-score standardises each data set's score
distribution away, so it reaches similar values on noise and on real
modules and has no power as a test statistic.
"""
from concurrent.futures import ProcessPoolExecutor
from typing import Callable

import networkx as nx
import numpy as np
import pandas as pd

from pymantra.network.enrichment.LocalSearch import MetaboliteLocalSearch
from pymantra.network.enrichment_functions import (
    add_reaction_estimates, compute_reaction_estimates)


def degree_preserving_rewiring(
    graph: nx.DiGraph, n_swaps: int = None, seed: int = 0
) -> nx.DiGraph:
    """Degree-preserving rewiring of a metabolite-reaction graph

    Swaps (m1 -> r1, m2 -> r2) to (m1 -> r2, m2 -> r1) among substrate edges
    only, and likewise among product edges, so every node keeps its number
    of substrate and product edges, the graph stays bipartite and roles
    (substrate/product) are kept. Swaps creating a duplicate edge or a
    metabolite on both sides of a reaction are rejected.

    Parameters
    ----------
    graph : nx.DiGraph
        Metabolite-reaction graph with node attribute 'node_type' and edge
        attribute 'edge_type' ("SUBSTRATE" / "PRODUCT")
    n_swaps : int, optional
        Number of attempted swaps, default 10 x number of edges
    seed : int, 0
        Random seed
    """
    rng = np.random.default_rng(seed)
    randomized = graph.copy()
    if n_swaps is None:
        n_swaps = 10 * randomized.number_of_edges()
    # orient every edge as (metabolite, reaction)
    edges = {
        role: [
            (u, v) if graph.nodes[u]["node_type"] == "metabolite" else (v, u)
            for u, v, t in graph.edges(data="edge_type") if t == role
        ]
        for role in ("SUBSTRATE", "PRODUCT")
    }
    linked = {
        (m, r) for role_edges in edges.values() for m, r in role_edges}
    roles = list(edges)
    for _ in range(n_swaps):
        role_edges = edges[roles[rng.integers(2)]]
        i, j = rng.integers(len(role_edges), size=2)
        (m1, r1), (m2, r2) = role_edges[i], role_edges[j]
        if m1 == m2 or r1 == r2 or (m1, r2) in linked or (m2, r1) in linked:
            continue
        linked -= {(m1, r1), (m2, r2)}
        linked |= {(m1, r2), (m2, r1)}
        role_edges[i], role_edges[j] = (m1, r2), (m2, r1)
    randomized.remove_edges_from(list(graph.edges))
    randomized.add_edges_from(
        (m, r, {"edge_type": "SUBSTRATE"}) for m, r in edges["SUBSTRATE"])
    randomized.add_edges_from(
        (r, m, {"edge_type": "PRODUCT"}) for m, r in edges["PRODUCT"])
    return randomized


def _best_module(graph, estimates, sample_groups, control_group, seed,
                 n_repeats, min_comp_size, lso_kwargs):
    """Best module over components and repeats: summed node `score`,
    `module`, `search_score`, `fraction` of the positive node score in the
    module, `node_scores` and `bum_params`"""
    graph = graph.copy()
    add_reaction_estimates(graph, sample_groups, estimates,
                           control_group=control_group)
    np.random.seed(seed)
    lso = MetaboliteLocalSearch(graph, **lso_kwargs)
    best = (-np.inf, set())
    for _ in range(n_repeats):
        lso.run_local_search(groups=("0", "1"), min_comp_size=min_comp_size)
        for result in lso.solution:
            if result.score > best[0]:
                best = (result.score, set(result.subgraph))
    scores = lso.node_scores
    module_score = sum(scores[n] for n in best[1])
    positive = sum(v for v in scores.values() if v > 0)
    return {"score": module_score, "module": best[1], "search_score": best[0],
            "fraction": module_score / positive if positive > 0 else 0.,
            "node_scores": scores, "bum_params": lso.bum_params}


def _null_job(args):
    kind, graph, data, estimates, groups, control_group, seed, \
        n_repeats, min_comp_size, statistic, score, permute, lso_kwargs = args
    rng = np.random.default_rng(seed)
    if kind == "label":
        groups = permute(groups, rng)
    elif kind == "score":
        nodes = sorted(lso_kwargs["node_scores"])
        values = rng.permutation([lso_kwargs["node_scores"][n] for n in nodes])
        lso_kwargs = {**lso_kwargs, "node_scores": dict(zip(nodes, values))}
    else:
        graph = degree_preserving_rewiring(graph, seed=seed)
        estimates = compute_reaction_estimates(graph, data,
                                               statistic=statistic,
                                               score=score)
    res = _best_module(graph, estimates, groups, control_group, seed,
                       n_repeats, min_comp_size, lso_kwargs)
    return res["score"], res["fraction"]


def _empirical_pvalue(null: np.ndarray, observed: float,
                      tol: float = 1e-6) -> float:
    """(1 + #null >= observed) / (1 + n), near-ties counted as >=

    Without signal the BUM fit often degenerates (all node scores ~0), so
    observed and null sums tie up to float noise; counting those as ties
    keeps the p-value from being decided by rounding.
    """
    return float((1 + (null >= observed - tol).sum()) / (1 + null.size))


def _shuffle(groups: pd.Series, rng: np.random.Generator) -> pd.Series:
    return pd.Series(rng.permutation(groups.to_numpy()), index=groups.index)


def module_significance(
    graph: nx.DiGraph,
    metabolite_data: pd.DataFrame,
    sample_groups: pd.Series,
    control_group=None,
    n_permutations: int = 100,
    n_rewirings: int = 100,
    n_score_permutations: int = 0,
    permute: Callable = _shuffle,
    statistic: str = "correlation",
    score: str = "coupling",
    n_repeats: int = 1,
    min_comp_size: int = 25,
    seed: int = 0,
    n_jobs: int = 1,
    fix_bum_fit: bool = True,
    **lso_kwargs,
) -> dict:
    """Best local search module and its significance under two nulls

    Parameters
    ----------
    graph : nx.DiGraph
        Metabolite-reaction graph
    metabolite_data : pd.DataFrame
        Samples in rows, metabolites in columns
    sample_groups : pd.Series
        Group label per sample (two groups)
    control_group : any, optional
        Control label, default the first label in `sample_groups`
    n_permutations : int, 100
        Label permutations (0 skips this null)
    n_rewirings : int, 100
        Degree-preserving rewirings (0 skips this null)
    n_score_permutations : int, 0
        Node score permutations on the real graph (0 skips this null)
    permute : Callable, optional
        `permute(sample_groups, rng) -> pd.Series`. Default: plain shuffle,
        which is only valid for independent samples; pass a within-pair
        permutation for paired designs.
    statistic : str, "correlation"
        Reaction estimate statistic, see
        :py:func:`compute_reaction_estimates`
    score : str, "coupling"
        Reaction score, "coupling" or "shift", see
        :py:func:`compute_reaction_estimates`; used for the observed and
        the rewired-graph estimates
    n_repeats : int, 1
        Local search repeats per run; the module with the best search
        score over repeats counts
    min_comp_size : int, 25
        Minimum reaction-graph component size searched
    seed : int, 0
        Random seed
    n_jobs : int, 1
        Processes for the null runs
    fix_bum_fit : bool, True
        Score label-permutation and rewiring runs with the BUM fit of the
        observed data instead of refitting each run. Without signal a refit
        often degenerates (all node scores ~0), so null sums tie with or
        beat the observed one by float noise; with a fixed fit all runs are
        scored by the same function of their p-values.
    lso_kwargs
        :class:`MetaboliteLocalSearch` arguments; defaults: temp=10,
        delta_min=1e-4, l_min=5, l_max=None (all reactions), max_iter=40,
        objective_function="bum" (required: the test statistic uses its
        node scores)

    Returns
    -------
    dict
        `module` of the real data, its summed BUM node `score` (the test
        statistic), `search_score` (the search objective), `fraction` (of
        the positive node score in the module) and `bum_params`; per null
        ("label_permutation", "rewiring", "score_permutation") the null
        `scores` and `fractions` and the empirical `pvalue` and
        `fraction_pvalue`, (1 + #null >= observed) / (1 + n), null values
        within 1e-6 of the observed counted as ties
    """
    if control_group is None:
        control_group = sample_groups.iloc[0]
    lso_kwargs = {"temp": 10., "delta_min": 1e-4, "l_min": 5,
                  "l_max": None, "max_iter": 40,
                  "objective_function": "bum", **lso_kwargs}
    estimates = compute_reaction_estimates(graph, metabolite_data,
                                           statistic=statistic, score=score)
    observed = _best_module(
        graph, estimates, sample_groups, control_group, seed, n_repeats,
        min_comp_size, lso_kwargs)
    out = {k: observed[k] for k in
           ("score", "module", "search_score", "fraction", "bum_params")}
    null_kwargs = {
        "label": {"bum_params": observed["bum_params"]} if fix_bum_fit
        else {},
        "score": {"node_scores": observed["node_scores"]},
    }
    null_kwargs["rewiring"] = null_kwargs["label"]
    names = {"label": "label_permutation", "rewiring": "rewiring",
             "score": "score_permutation"}
    for kind, n in (("label", n_permutations), ("rewiring", n_rewirings),
                    ("score", n_score_permutations)):
        if not n:
            continue
        kwargs = {**lso_kwargs, **null_kwargs[kind]}
        jobs = [(kind, graph, metabolite_data, estimates, sample_groups,
                 control_group, seed + i + 1, n_repeats, min_comp_size,
                 statistic, score, permute, kwargs) for i in range(n)]
        if n_jobs > 1:
            with ProcessPoolExecutor(n_jobs) as pool:
                null = list(pool.map(_null_job, jobs))
        else:
            null = [_null_job(job) for job in jobs]
        null, fractions = np.array(null).T
        out[names[kind]] = {
            "scores": null.tolist(),
            "pvalue": _empirical_pvalue(null, observed["score"]),
            "fractions": fractions.tolist(),
            "fraction_pvalue": _empirical_pvalue(
                fractions, observed["fraction"]),
        }
    return out
