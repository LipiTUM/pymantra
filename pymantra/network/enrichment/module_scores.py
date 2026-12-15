"""Node scores and size null for the summed local search objective

Node scores follow the beta-uniform mixture (BUM) approach of Pounds &
Morris (2003) as used for maximum-scoring subgraphs by Dittrich et al.
(2008): p-values are modelled as noise (uniform) plus signal
(Beta(a, 1)), and each node gets the log-likelihood ratio of signal vs.
noise at an FDR threshold, which is positive for nodes more significant
than the threshold and negative otherwise. Summed over a subgraph,
noise nodes therefore cost score, so the solution size follows from the
data.

The size null holds the mean and SD of the summed score of random
connected subgraphs per size, so the search can maximise a size-calibrated
z-score (jActiveModules-style, Ideker et al. 2002).
"""
from typing import Dict, Tuple

import networkx as nx
import numpy as np
from scipy.optimize import minimize
from scipy.stats import ranksums


def node_pvalues(vec_group_data: Dict[str, dict],
                 groups: Tuple[str, str]) -> Dict[str, float]:
    """Rank-sum p-value per node from its per-group sample values"""
    return {
        node: ranksums(data[groups[0]], data[groups[1]]).pvalue
        for node, data in vec_group_data.items()
    }


def bum_fit(pvals: np.ndarray) -> Tuple[float, float]:
    r"""Maximum-likelihood fit of :math:`f(p) = \lambda + (1 - \lambda) a
    p^{a - 1}` (Pounds & Morris 2003)

    NaN p-values count as p = 1.

    Returns
    -------
    Tuple[float, float]
        :math:`\lambda` (mixing weight of the uniform) and :math:`a`
    """
    pvals = np.clip(np.nan_to_num(
        np.asarray(pvals, dtype=float), nan=1.), 1e-300, 1.)
    logp = np.log(pvals)

    def nll(theta):
        lam, a = 1 / (1 + np.exp(-theta))
        return -np.log(lam + (1 - lam) * a * np.exp((a - 1) * logp)).sum()

    theta = minimize(nll, x0=np.zeros(2), method="Nelder-Mead").x
    lam, a = 1 / (1 + np.exp(-theta))
    return float(lam), float(a)


def bum_scores(pvals: Dict[str, float], fdr: float = .05,
               params: Tuple[float, float] = None) -> Dict[str, float]:
    r"""BUM log-likelihood node scores (Dittrich et al. 2008)

    :math:`s(p) = (a - 1)(\log p - \log \tau)`, with :math:`\tau` the
    p-value threshold at which the BUM-estimated FDR equals `fdr`. Positive
    for :math:`p < \tau`, negative otherwise.

    Parameters
    ----------
    pvals : Dict[str, float]
        Node -> p-value
    fdr : float, 0.05
        FDR level setting the zero point of the scores. Lower values give
        fewer positive nodes and smaller modules.
    params : Tuple[float, float], optional
        BUM fit (:math:`\lambda`, :math:`a`) to use instead of fitting
        `pvals`, e.g. the fit of the observed data for permutation nulls.
        The factor :math:`a - 1` is common to all nodes, so module choice
        and module rankings depend on the fit only through :math:`\tau`.

    Returns
    -------
    Dict[str, float]
        Node -> score. NaN p-values (not testable) score as p = 1.
    """
    nodes = list(pvals)
    p = np.array([pvals[n] for n in nodes], dtype=float)
    p = np.clip(np.nan_to_num(p, nan=1.), 1e-300, 1.)
    lam, a = bum_fit(p) if params is None else params
    pi = lam + (1 - lam) * a
    # FDR(tau) = pi tau / (lam tau + (1 - lam) tau^a) = fdr
    with np.errstate(divide="ignore", invalid="ignore"):
        tau = ((pi - fdr * lam) / (fdr * (1 - lam))) ** (1 / (a - 1))
    # no signal (a -> 1, lam -> 1): no p-value reaches the FDR
    # ponytail: clamp instead of special-casing degenerate fits
    tau = float(np.clip(np.nan_to_num(tau, nan=1e-300), 1e-300, 1.))
    scores = (a - 1) * (np.log(p) - np.log(tau))
    return dict(zip(nodes, scores.tolist()))


def size_null(
    graph: nx.Graph, scores: Dict[str, float], max_size: int,
    n_samples: int = 1000, seed: int = 0
) -> Tuple[np.ndarray, np.ndarray]:
    """Mean and SD of the summed node score of random connected subgraphs

    Each sample grows one random connected subgraph from a random start
    node, adding a uniformly drawn neighbour of the current subgraph per
    step; its prefixes are the samples for all sizes up to `max_size` (or
    the component size). Sizes without at least two samples take the values
    of the largest smaller size.

    The prefixes are not uniform samples of all connected subgraphs of a
    size (random growth favours compact, hub-adjacent sets), so the null is
    approximate.

    Returns
    -------
    Tuple[np.ndarray, np.ndarray]
        Arrays of length `max_size + 1`, indexed by subgraph size (index 0
        unused)
    """
    rng = np.random.default_rng(seed)
    nodes = list(graph.nodes)
    sums = [[] for _ in range(max_size + 1)]
    for _ in range(n_samples):
        start = nodes[rng.integers(len(nodes))]
        chosen, total = {start}, scores.get(start, 0.)
        sums[1].append(total)
        frontier = list(graph.neighbors(start))
        in_frontier = set(frontier)
        for k in range(2, max_size + 1):
            if not frontier:
                break
            i = rng.integers(len(frontier))
            nxt = frontier[i]
            frontier[i] = frontier[-1]
            frontier.pop()
            in_frontier.discard(nxt)
            chosen.add(nxt)
            total += scores.get(nxt, 0.)
            sums[k].append(total)
            for nb in graph.neighbors(nxt):
                if nb not in chosen and nb not in in_frontier:
                    frontier.append(nb)
                    in_frontier.add(nb)
    mean, sd = np.zeros(max_size + 1), np.ones(max_size + 1)
    for k in range(1, max_size + 1):
        if len(sums[k]) >= 2:
            mean[k], sd[k] = np.mean(sums[k]), np.std(sums[k], ddof=1)
        else:
            mean[k], sd[k] = mean[k - 1], sd[k - 1]
    return mean, sd
