from typing import Dict, Tuple, Union
import numpy as np
import pandas as pd
from scipy.stats import norm, spearmanr

from pymantra.network.enrichment.spearman import spearmans_correlation


def fisher_z_test(
    r1: np.ndarray, n1: int, r2: np.ndarray, n2: int,
    spearman: bool = False
) -> np.ndarray:
    """Test whether two (Spearman/Pearson) correlation coefficients differ

    Uses the Fisher z-transformation to test the null hypothesis that `r1`
    and `r2`, computed on independent samples of size `n1` and `n2`, come
    from populations with the same correlation.

    Parameters
    ----------
    r1 : np.ndarray
        Correlation coefficient(s) for group 1
    n1 : int
        Sample size group 1 was computed on
    r2 : np.ndarray
        Correlation coefficient(s) for group 2, same shape as `r1`
    n2 : int
        Sample size group 2 was computed on
    spearman : bool, False
        Use the Fieller et al. (1957) variance 1.06 / (n - 3) for Spearman
        correlations instead of the Pearson 1 / (n - 3)

    Returns
    -------
    np.ndarray
        Two-sided p-value(s), same shape as `r1`/`r2`
    """
    # |r| = 1 (collinear pair) has an infinite z; keep it finite so two
    # perfect correlations compare equal (p = 1) instead of giving nan
    bound = 1 - 1e-12
    z1 = np.arctanh(np.clip(r1, -bound, bound))
    z2 = np.arctanh(np.clip(r2, -bound, bound))
    c = 1.06 if spearman else 1.
    se = np.sqrt(c / (n1 - 3) + c / (n2 - 3))
    z = (z1 - z2) / se
    return 2 * norm.sf(np.abs(z))


def permutation_correlation_test(
    x1: np.ndarray, y1: np.ndarray, x2: np.ndarray, y2: np.ndarray,
    n_perms: int = 1000, seed: int = 0
) -> float:
    """Permutation test for a difference in Spearman correlation

    Fallback for `fisher_z_test` when sample sizes are small and/or unequal.
    Pools both groups' samples and repeatedly re-splits them into groups of
    the original sizes to build an empirical null distribution for the
    correlation difference.

    Parameters
    ----------
    x1, y1 : np.ndarray
        Paired samples for group 1
    x2, y2 : np.ndarray
        Paired samples for group 2
    n_perms : int, 1000
        Number of label permutations
    seed : int, 0
        Random seed

    Returns
    -------
    float
        Two-sided empirical p-value
    """
    n1 = x1.shape[0]
    x = np.concatenate([x1, x2])
    y = np.concatenate([y1, y2])
    observed = spearmanr(x1, y1)[0] - spearmanr(x2, y2)[0]

    rng = np.random.default_rng(seed)
    idx = np.arange(x.shape[0])
    null_diffs = np.zeros(n_perms)
    for i in range(n_perms):
        rng.shuffle(idx)
        g1, g2 = idx[:n1], idx[n1:]
        null_diffs[i] = (
            spearmanr(x[g1], y[g1])[0] - spearmanr(x[g2], y[g2])[0])

    return (np.abs(null_diffs) >= np.abs(observed)).mean()


def differential_correlation(
    residuals: Union[Dict[str, pd.Series], pd.DataFrame],
    groups: pd.Series, multiomics_data: pd.DataFrame,
    comparison: Tuple[str, str] = None, method: str = "fisher",
    n_perms: int = 1000, seed: int = 0, **kwargs
) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """Test for a group difference in multi-omics/reaction correlation

    Fixes the previous approach of thresholding each group's correlations at
    p<0.05 independently and subtracting counts, which is not a statistical
    test and is biased by unequal group sizes. Runs
    :py:func:`associate_multiomics_ld` per group and tests the difference in
    correlation coefficients directly.

    Parameters
    ----------
    residuals : Dict[str, pd.Series] | pd.DataFrame
        As in :py:func:`associate_multiomics_ld`
    groups : pd.Series
        Sample group annotation
    multiomics_data : pd.DataFrame
        Multi-omics data to associate the reactions to
    comparison : Tuple[str, str], optional
        Groups to compare, see :py:func:`associate_multiomics_ld`
    method : str, "fisher"
        Either "fisher" (closed-form Fisher z-test, fast, assumes
        reasonably large samples) or "permutation" (empirical, safer for
        small/unequal group sizes)
    n_perms : int, 1000
        Number of permutations, only used if `method` is "permutation"
    seed : int, 0
        Random seed, only used if `method` is "permutation"
    kwargs
        Additional keyword arguments passed to
        :py:func:`associate_multiomics_ld`

    Returns
    -------
    Tuple[pd.DataFrame, pd.DataFrame]
        Correlation difference (group 1 - group 2) and two-sided p-values,
        both as multi-omics x reaction data frames
    """
    associations, _ = associate_multiomics_ld(
        residuals, groups, multiomics_data, comparison=comparison, **kwargs)
    if comparison is None:
        comparison = list(associations.keys())
    group1, group2 = comparison
    r1, r2 = associations[group1], associations[group2]
    n1 = int((groups == group1).sum())
    n2 = int((groups == group2).sum())

    diff_r = r1 - r2
    if method == "fisher":
        diff_pvals = pd.DataFrame(
            fisher_z_test(r1.values, n1, r2.values, n2),
            index=r1.index, columns=r1.columns
        )
    elif method == "permutation":
        res_df = (
            pd.DataFrame.from_dict(residuals)
            if isinstance(residuals, dict) else residuals)
        group_mask = groups == group1
        pvals = np.zeros(r1.shape)
        for i, feature in enumerate(r1.index):
            for j, reaction in enumerate(r1.columns):
                pvals[i, j] = permutation_correlation_test(
                    multiomics_data.loc[group_mask, feature].values,
                    res_df.loc[group_mask, reaction].values,
                    multiomics_data.loc[~group_mask, feature].values,
                    res_df.loc[~group_mask, reaction].values,
                    n_perms=n_perms, seed=seed
                )
        diff_pvals = pd.DataFrame(pvals, index=r1.index, columns=r1.columns)
    else:
        raise ValueError(
            f"'method' must be 'fisher' or 'permutation', not {method}")

    return diff_r, diff_pvals


def associate_multiomics_ld(
    residuals: Union[Dict[str, pd.Series], pd.DataFrame],
    groups: pd.Series, multiomics_data: pd.DataFrame,
    comparison: Tuple[str, str] = None,
    pval_thresh: float = 1.,
    use_pvals: bool = False
) -> Tuple[Dict[str, pd.DataFrame], Dict[str, pd.DataFrame]]:
    """Associate multi-omics data with reaction changes

    Associate changes in microbiome or transcriptome compositions to changes
    in reaction activity using Spearman's correlation. More precisely
    multi-omics values are correlated with the explained variance in the linear
    reaction models (see :py:func:`pymantra.network.per_sample_ld_estimation`
    for details)

    Parameters
    ----------
    residuals : Dict[str, pd.Series] | pd.DataFrame
        (Normalized) residuals from the reaction models per reaction.
        Either a dictionary of (reaction name, pd.Series) or a
        (sample x reaction) pd.DataFrame containing the residuals
    groups : pd.Series
        Sample group annotation. The indices must match those in the values
        of `residuals`
    multiomics_data : pd.DataFrame
        Multi-omics data to associate the reactions to.
    comparison : Tuple[str, str], optional
        Groups to compare. If there are more than 2 groups in `groups`,
        this parameter is required. Else it can be used to set the order
        in which the groups are used.
    pval_thresh : float, 1.0
        p-value threshold to set correlation values to zero. With the default
        of 1 all correlation values are kept. To set all non-significant
        correlation values to 0, set this parameter to e.g. 0.05
    use_pvals : bool, False
        *Experimental*
        Whether to compute the associations against the residuals or the
        p-values of the residuals. *Currently, True is not recommended.*

    Returns
    -------
    Tuple[Dict[str, pd.DataFrame], Dict[str, pd.DataFrame]]
        2-tuple where the first elements are correlations per group as a
        data frame of multi-omics x reaction and the second element are the
        correlation p-values per group in the same format as the correlations
    """
    # rows - samples, columns - reactions
    associations = {}
    pvals = {}
    # TODO: confounder correction here as well?
    if isinstance(residuals, dict):
        res_df = pd.DataFrame.from_dict(residuals)
    else:
        res_df = residuals
    # n_org = organism_data.shape[1]
    if comparison is None:
        comparison = np.unique(groups)
        if comparison.size != 2:
            raise ValueError(
                "'groups' must contain exactly 2 different groups when "
                f"'comparison' is None, but {comparison.size} unique groups "
                "found!"
            )
    for group in comparison:
        group_mask = groups == group

        n_group = group_mask.sum()
        if n_group < 3:
            raise ValueError(
                "At least three samples are required to compute multi-omics "
                f"associations, but only {n_group} found for group {group}!"
            )

        if use_pvals:
            res_pvals = 1 - (norm.sf(np.abs(res_df.loc[group_mask, :])) * 2)
            coeffs, group_pvals = spearmans_correlation(
                multiomics_data.loc[group_mask, :].values, res_pvals
            )
        else:
            coeffs, group_pvals = spearmans_correlation(
                multiomics_data.loc[group_mask, :].values,
                res_df.loc[group_mask, :].values
            )

        to_drop = np.mean(np.isnan(coeffs), axis=0) == 1

        coeffs[group_pvals > pval_thresh] = 0
        associations[group] = pd.DataFrame(
            coeffs[:, ~to_drop],
            index=multiomics_data.columns,
            columns=res_df.columns[~to_drop]
        )
        pvals[group] = pd.DataFrame(
            group_pvals[:, ~to_drop],
            index=multiomics_data.columns,
            columns=res_df.columns[~to_drop]
        )
    return associations, pvals
