"""
Exceedance-based statistical analysis of particle size distributions.
"""

import os
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

from .distributions import (
    exponential_exceedance, weibull_exceedance,
    normal_exceedance, logistic_exceedance,
)
from .density_based_analysis import _combine_histograms
from .histogram_concordance import interval_issue, sampling_measures
from .minsearch import minsearch


def exceedance_based_analysis(v, sample_new, method, rd, idx, num, mtype,
                              nbins=16):
    """
    Exceedance-based analysis of particle size distributions.

    Parameters
    ----------
    v : list of ndarray
        Each element contains particle size measurements from a sample.
    sample_new : dict
        Must contain 'Depth', 'Area', 'px2m' arrays.
    method : dict
        Must contain 'minsearch' string.
    rd : str
        Output directory for statistics.
    idx : int
        Figure / group index.
    num : str
        Numeric string identifier for filenames.
    mtype : list of str
        Measurement types ('2D', '3D', '3Dstereo').
    nbins : int, optional
        Number of points of the bin-edge grid used to build the combined
        histogram (default 16).

    Returns
    -------
    X2, Nu, Sigma : ndarray (4,)
    """
    Nm = len(v)

    # ---- Data: compute log10 of particle sizes (exclude zeros) --------------
    minima = np.zeros(Nm)
    log10v = [None] * Nm
    for j in range(Nm):
        v_nozero = v[j][v[j] != 0]
        log10v[j] = np.log10(v_nozero)
        minima[j] = np.min(log10v[j])

    # sort measurements from left (smaller) to right (larger)
    idx_sorted = np.argsort(minima)
    log10v = [log10v[k] for k in idx_sorted]
    mtype = [mtype[k] for k in idx_sorted]

    if len(set(mtype)) > 1:
        raise ValueError(
            'Cannot combine datasets with different measurement types: '
            f'{mtype}.'
        )

    interval_min = np.array([np.min(values) for values in log10v])
    interval_max = np.array([np.max(values) for values in log10v])
    issue = interval_issue(interval_min, interval_max)
    if issue:
        raise ValueError(f'Cannot fit exceedance model: {issue}.')

    # ---- Define bins --------------------------------------------------------
    all_vals = np.concatenate(log10v)
    bin_edges = np.linspace(all_vals.min(), all_vals.max(), nbins)
    bin_centers = bin_edges[:-1] + np.abs(np.diff(bin_edges)) / 2

    # Use the same pooled counts per unit exposure as the density fit.
    total, measure = sampling_measures(sample_new, v, mtype[0] == '3Dstereo')
    density, sigma_density = _combine_histograms(
        log10v, bin_edges, interval_min, interval_max,
        total[idx_sorted], measure[idx_sorted],
    )
    widths = np.diff(bin_edges)
    contributions = density * widths
    variances = (sigma_density * widths)**2
    total_density = contributions.sum()
    Sprime = np.cumsum(contributions[::-1])[::-1] / total_density
    tail_variance = np.cumsum(variances[::-1])[::-1]
    lower_variance = np.maximum(0, variances.sum() - tail_variance)
    sigma = np.sqrt((1 - Sprime)**2 * tail_variance + Sprime**2 * lower_variance)
    sigma /= total_density

    # ---- Prepare fitting data -----------------------------------------------
    data = {
        'x': 10.0**bin_centers,
        'y': Sprime,
        'sigma': sigma.copy(),
    }
    data['sigma'][0] = 1.0
    data['sigma'][-1] = 1.0

    params = {
        'low_bound':  np.array([all_vals.min(), 1e-10]),
        'high_bound': np.array([all_vals.max(), 1.0]),
    }

    # ---- Fitting ------------------------------------------------------------
    print('#### Fitting based on exceedance ####')
    p_exp, x2_exp = minsearch(params, data, 'Exponential', 'Exceedance', method['minsearch'])
    p_wei, x2_wei = minsearch(params, data, 'Weibull',     'Exceedance', method['minsearch'])
    p_nor, x2_nor = minsearch(params, data, 'Normal',      'Exceedance', method['minsearch'])
    p_log, x2_log = minsearch(params, data, 'Logistic',    'Exceedance', method['minsearch'])

    # ---- Plot ---------------------------------------------------------------
    fig = plt.figure(idx)
    ax = fig.add_subplot(1, 2, 2)

    ax.bar(bin_centers, Sprime, width=np.diff(bin_edges)[0] * 0.8,
           color='steelblue', label='Data')

    if mtype[0] == '2D':
        xlab = r'$\log_{10}(v)$, $v$ = particle area (m$^2$)'
    else:
        xlab = r'$\log_{10}(v)$, $v$ = particle volume (m$^3$)'

    xgrid = 10.0**np.linspace(bin_centers.min() - 2, bin_centers.max() + 1, 100)
    ax.plot(np.log10(xgrid), exponential_exceedance(p_exp, xgrid), 'b',  label='Exponential')
    ax.plot(np.log10(xgrid), weibull_exceedance(p_wei, xgrid),     'r',  label='Weibull')
    ax.plot(np.log10(xgrid), normal_exceedance(p_nor, xgrid),       'k',  label='Normal')
    ax.plot(np.log10(xgrid), logistic_exceedance(p_log, xgrid),     'm',  label='Logistic')
    ax.legend()
    ax.set_xlabel(xlab)
    ax.set_ylabel('Exceedance')

    # Add the best exceedance fit to the second panel of the additional figure.
    best_index = int(np.argmin([x2_exp, x2_wei, x2_nor, x2_log]))
    best_exceedance, best_parameters, best_color, best_name = [
        (exponential_exceedance, p_exp, 'b', 'Exponential'),
        (weibull_exceedance, p_wei, 'r', 'Weibull'),
        (normal_exceedance, p_nor, 'k', 'Normal'),
        (logistic_exceedance, p_log, 'm', 'Logistic'),
    ][best_index]
    best_fig = plt.figure(-idx)
    best_fig.set_size_inches(13.3, 5.3)
    best_fig.patch.set_facecolor('white')
    best_ax = best_fig.add_subplot(1, 2, 2)
    best_ax.bar(bin_centers, Sprime, width=np.diff(bin_edges)[0] * 0.8,
                color='steelblue', label='Data')
    best_ax.plot(np.log10(xgrid), best_exceedance(best_parameters, xgrid),
                 best_color, label=best_name)
    best_ax.legend()
    best_ax.set_xlabel(xlab)
    best_ax.set_ylabel('Exceedance')

    # ---- Save table ---------------------------------------------------------
    table_data = {
        'Distribution': ['Exponential', 'Weibull', 'Normal', 'Logistic'],
        'chi2':  [x2_exp, x2_wei, x2_nor, x2_log],
        'nu':    [p_exp[0], p_wei[0], p_nor[0], p_log[0]],
        'sigma': [p_exp[1], p_wei[1], p_nor[1], p_log[1]],
    }
    base_name = f'ExceedanceBasedFitting_{num}'
    df = pd.DataFrame(table_data)
    df.to_csv(os.path.join(rd, base_name + '.csv'), sep='\t', index=False)

    # ---- Return vectors -----------------------------------------------------
    X2    = np.array([x2_exp,   x2_wei,   x2_nor,   x2_log])
    Nu    = np.array([p_exp[0], p_wei[0], p_nor[0], p_log[0]])
    Sigma = np.array([0.0,      p_wei[1], p_nor[1], p_log[1]])

    return X2, Nu, Sigma
