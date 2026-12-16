"""Label-free per-sample substrate-product coupling scores"""
from typing import Dict, List, Tuple

import numpy as np
import pandas as pd


def coupling_scores(
    data: pd.DataFrame,
    reactions: Dict[str, Tuple[List[str], List[str]]],
    statistic: str = "correlation",
) -> Tuple[pd.DataFrame, pd.DataFrame]:
    r"""Per-sample coupling and shift scores per reaction

    Both scores are computed on features standardised over all samples, so
    they never use group labels: any group comparison on them is a valid
    test under exchangeable samples, and swapping substrates and products
    of a reaction leaves the coupling score unchanged.

    For a substrate-product pair with standardised values :math:`z_S, z_P`
    and correlation :math:`\rho` over all samples:

    - coupling, `statistic="correlation"`:
      :math:`z_S z_P - \frac{\rho}{2}(z_S^2 + z_P^2) + \rho`, the per-sample
      contribution to the correlation (influence function; equals LIONESS
      for Pearson correlation to first order, Kuijjer et al. 2019). A
      group's mean estimates its correlation, so lower signal-to-noise in
      one group reads as decoupling.
    - coupling, `statistic="covariance"`: :math:`z_S z_P`, the per-sample
      contribution to the covariance. Unaffected by added noise in one
      metabolite, but also responds to variance changes of coupled
      metabolites.
    - shift: :math:`(z_P - z_S) / \sqrt{2}`, the difference of the
      standardised product and substrate (a standardised log ratio on log
      data): the product moved relative to its substrate. The sign is
      fixed, not taken from :math:`\rho`: a change of the reaction itself
      (e.g. of its enzyme) moves substrate and product in opposite
      directions, so with large effects the pooled :math:`\rho` flips sign
      and a :math:`\rho`-signed residual would cancel the effect. Swapping
      substrates and products flips its sign.

    Reactions with several pairs average the pair scores weighted by
    :math:`|\rho|`, with each pair's coupling aligned to positive
    :math:`\rho`.

    Neither score can attribute a change caused by an unmeasured source or
    sink of a metabolite (transport, unmeasured reactions).

    Parameters
    ----------
    data : pd.DataFrame
        Metabolite data, samples in rows, metabolites in columns
    reactions : Dict[str, Tuple[List[str], List[str]]]
        Reaction -> (substrates, products)
    statistic : str, "correlation"
        "correlation" or "covariance", see above

    Returns
    -------
    Tuple[pd.DataFrame, pd.DataFrame]
        Coupling and shift scores, samples in rows, reactions in columns.
        Reactions without a substrate-product pair of distinct metabolites
        are left out.
    """
    if statistic not in ("correlation", "covariance"):
        raise ValueError(
            f"'statistic' must be 'correlation' or 'covariance', not "
            f"{statistic}"
        )
    x = data.to_numpy(dtype=float)
    z = (x - x.mean(axis=0)) / x.std(axis=0)
    rho = (z.T @ z) / len(z)
    col = {m: i for i, m in enumerate(data.columns)}

    coupling, shift = {}, {}
    for reaction, (substrates, products) in reactions.items():
        pairs = [(col[s], col[p]) for s in substrates for p in products
                 if s != p]
        if not pairs:
            continue
        s_idx, p_idx = map(list, zip(*pairs))
        r = rho[s_idx, p_idx]
        sign = np.where(r < 0, -1., 1.)
        w = np.abs(r)
        w = w / w.sum() if w.sum() > 0 else np.full(len(pairs), 1 / len(pairs))
        zs, zp = z[:, s_idx], z[:, p_idx]
        cpl = sign * zs * zp
        if statistic == "correlation":
            cpl = cpl - np.abs(r) / 2 * (zs ** 2 + zp ** 2) + np.abs(r)
        coupling[reaction] = (w * cpl).sum(axis=1)
        shift[reaction] = (w * (zp - zs)).sum(axis=1) / np.sqrt(2)
    return (pd.DataFrame(coupling, index=data.index),
            pd.DataFrame(shift, index=data.index))
