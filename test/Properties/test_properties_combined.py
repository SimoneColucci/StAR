"""Generate paired Properties experiments with full and half-size overlaps."""

import sys
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import expon, fisk, lognorm, weibull_min

HERE = Path(__file__).resolve().parent
PROJECT_ROOT = HERE.parents[1]
sys.path.insert(0, str(PROJECT_ROOT))

from src.bubble_properties.statistics.density_based_analysis import _combine_histograms
from src.bubble_properties.statistics.distributions import (
    exponential_density, logistic_density, normal_density, weibull_density,
)
from src.bubble_properties.statistics.histogram_concordance import (
    density_ratio_interval,
)
from src.bubble_properties.statistics.minsearch import minsearch


REMOVAL_LEVELS = (45, 35, 26, 20, 10, 0)


def experiment_families(true_density, scale):
    location = np.log10(scale)
    return [
        ('Exponential', expon(scale=scale), exponential_density,
         [true_density, location], 'Exponential'),
        ('Weibull', weibull_min(c=1.45, scale=scale), weibull_density,
         [true_density, location, 1/(1.45*np.log(10))], 'Weibull'),
        ('Lognormal', lognorm(s=.30*np.log(10), scale=scale), normal_density,
         [true_density, location, .30], 'Normal'),
        ('Loglogistic', fisk(c=3, scale=scale), logistic_density,
         [true_density, location, 1/(3*np.log(10))], 'Logistic'),
    ]


def fit_density(sizes, matrix, density_function, fit_name, grid):
    logs = [np.log10(values) for values in sizes]
    minima = np.array([values.min() for values in logs])
    maxima = np.array([values.max() for values in logs])
    total = matrix + np.array([values.sum() for values in sizes])
    edges = np.linspace(minima.min(), maxima.max(), 16)
    density, sigma = _combine_histograms(logs, edges, minima, maxima, total, matrix)
    norm = total.mean()
    sigma[sigma == 0] = 1/norm
    params, chi2 = minsearch(
        {'low_bound': [edges[0], 1e-10], 'high_bound': [edges[-1], 1.]},
        {'x': (edges[1:]+edges[:-1])/2, 'y': density*norm, 'sigma': sigma*norm},
        fit_name, 'Density', 'simplex',
    )
    params[0] /= norm
    return density_function(params, grid), params, chi2


def generate_experiment():
    measurement_dir = PROJECT_ROOT / 'data' / 'Measurements' / 'PropertiesSynthetic'
    measurement_dir.mkdir(exist_ok=True)
    true_density = 4e7
    scale = 1e-8
    families = experiment_families(true_density, scale)
    limits = np.array([[.08, 1.3], [.45, 4.]])*scale
    matrix = np.array([1e-4, 1e-3])
    pixels = np.array([1e-6, 2e-6])
    exposure_names = ['high', 'low']
    grid = np.linspace(np.log10(limits.min()), np.log10(limits.max()), 500)
    colors = plt.cm.viridis(np.linspace(.1, .9, len(REMOVAL_LEVELS)))
    records, inputs = [], []

    for family, distribution, density_function, truth, fit_name in families:
        rng = np.random.default_rng(42)
        samples = []
        for area, interval in zip(matrix, limits):
            lower, upper = distribution.cdf(interval)
            count = rng.poisson(area*true_density*(upper-lower))
            samples.append(distribution.ppf(rng.uniform(lower, upper, count)))
        draws = [rng.random(len(values)) for values in samples]
        full_left = np.log10(samples[1].min())
        full_right = np.log10(samples[0].max())
        full_width = full_right-full_left
        expected = density_function(truth, grid)
        fig, axes = plt.subplots(2, 2, figsize=(11, 7), sharex=True, sharey=True,
                                 layout='constrained')
        max_y = expected.max()
        for row, overlap in enumerate(('Full', 'Half')):
            shrink = full_width/4 if overlap == 'Half' else 0
            keep = [
                np.log10(samples[0]) <= full_right-shrink,
                np.log10(samples[1]) >= full_left+shrink,
            ]
            base = [values[mask] for values, mask in zip(samples, keep)]
            random_values = [values[mask] for values, mask in zip(draws, keep)]
            shared_min, shared_max = base[1].min(), base[0].max()
            if overlap == 'Half':
                np.testing.assert_allclose(np.log10(shared_max/shared_min), full_width/2, rtol=.02)
            shared = [(values >= shared_min) & (values < shared_max) for values in base]
            for affected, (ax, magnification) in enumerate(zip(axes[row], exposure_names)):
                ax.axvspan(np.log10(shared_min), np.log10(shared_max),
                           color='#ffe7ac', alpha=.65, label='Shared')
                ax.plot(grid, expected/1e7, '--', color='#222c38', label='True density')
                ax.set_title(f'Loss at {magnification} magnification')
                for removed, color in zip(REMOVAL_LEVELS, colors):
                    sizes = base.copy()
                    sizes[affected] = base[affected][(~shared[affected]) | (random_values[affected] < (100 - removed)/100)]
                    logs = [np.log10(values) for values in sizes]
                    minima = np.array([values.min() for values in logs])
                    maxima = np.array([values.max() for values in logs])
                    curve, params, chi2 = fit_density(
                        sizes, matrix, density_function, fit_name, grid,
                    )
                    max_y = max(max_y, curve.max())
                    ax.plot(grid, curve/1e7, color=color, label=f'{removed}% lost')
                    minimum, maximum = minima.max(), maxima.min()
                    counts = [np.count_nonzero((values >= minimum) & (values < maximum))
                              for values in logs]
                    ratio, ci_low, ci_high = density_ratio_interval(counts, matrix)
                    record = dict(family=family, overlap=overlap.lower(), affected_magnification=magnification,
                                  removed_percent=removed, overlap_log_width=maximum-minimum,
                                  high_count=counts[0], low_count=counts[1], ratio_high_low=ratio,
                                  ci95_lower=ci_low, ci95_upper=ci_high,
                                  fitted_number_density=params[0], fitted_location=params[1],
                                  reduced_chi_square=chi2,
                                  relative_curve_rmse=np.linalg.norm(curve-expected)/np.linalg.norm(expected))
                    if len(params) == 3:
                        record['fitted_sigma'] = params[2]
                    records.append(record)
                    for j, exposure_name in enumerate(exposure_names):
                        removed_percent = removed if j == affected else 0
                        # Preserve the existing measurement file identifiers.
                        tag = 100 - removed_percent
                        name = f'measurementsTable_{family}_{overlap.lower()}_{exposure_name}_{tag}_00{j+1}.csv'
                        destination = measurement_dir / name
                        if not any(item['file'] == name for item in inputs):
                            pd.DataFrame({'EquivDiameter': np.sqrt(4*sizes[j]/np.pi)}).to_csv(
                                destination, index=False,
                            )
                            inputs.append(dict(file=name, family=family, overlap=overlap.lower(),
                                               magnification=exposure_name, removed_percent=removed_percent,
                                               type='2D', px2m=pixels[j],
                                               crop_area=(matrix[j] + sizes[j].sum())/pixels[j]**2,
                                               matrix_area_m2=matrix[j]))
        fig.suptitle(f'{family} · combined density fits')
        axes[0, 0].legend(frameon=False, ncol=2, fontsize=8)
        axes[0, 0].set_ylim(0, 1.08*max_y/1e7)
        fig.supxlabel('log₁₀ particle area (m²)')
        fig.supylabel('Number density (×10⁷ per m² of matrix per log₁₀ interval)')
        fig.savefig(HERE / f'{family}_distributions_combined.png', dpi=160)
        plt.close(fig)

    result = pd.DataFrame(records)
    assert len(result) == len(families)*2*2*len(REMOVAL_LEVELS)
    assert np.isfinite(result['relative_curve_rmse']).all()
    result.rename(columns={'removed_percent': 'lost_percent'}).to_csv(
        HERE / 'Fitting_combined.csv', index=False,
    )
    pd.DataFrame(inputs).rename(columns={'removed_percent': 'lost_percent'}).to_csv(
        measurement_dir / 'Sample.csv', index=False,
    )

    fig, axes = plt.subplots(2, 2, figsize=(10, 7), sharex=True, layout='constrained')
    for ax, (family, *_rest) in zip(axes.flat, families):
        for (overlap, magnification), series in result[result.family == family].groupby(
                ['overlap', 'affected_magnification']):
            overlap_label = '100% shared' if overlap == 'full' else '50% shared'
            ax.plot(series.removed_percent, 100*series.relative_curve_rmse, marker='o',
                    color='#23669a' if magnification == 'high' else '#aa4538',
                    linestyle='-' if overlap == 'full' else '--',
                    label=f'{overlap_label} · {magnification} magnification loss')
        ax.set_title(family)
        ax.grid(axis='y', alpha=.2)
    axes[0, 0].legend(frameon=False, fontsize=8)
    fig.supxlabel('Particles lost from shared range (%)')
    fig.supylabel('Relative error (%)')
    fig.savefig(HERE / 'Fitting_error_combined.png', dpi=160)
    plt.close(fig)


if __name__ == '__main__':
    generate_experiment()


def test_pooled_density_and_uncertainty():
    for n in (1, 2, 3, 5):
        logs = [np.array([0., 1., 2.])] * n
        measure = np.arange(1., n + 1)
        density, sigma = _combine_histograms(
            logs, np.array([0., 2.]), np.zeros(n), np.full(n, 2.),
            measure, measure,
        )
        np.testing.assert_allclose(density, 3*n / (2*measure.sum()))
        np.testing.assert_allclose(sigma, np.sqrt(3*n) / (2*measure.sum()))


def test_partial_triple_overlap():
    logs = [np.array([0., 1.5, 3.]), np.array([1., 2.5, 4.]),
            np.array([2., 2.5, 5.])]
    measure = np.array([1., 2., 4.])
    density, sigma = _combine_histograms(
        logs, np.array([0., 5.]), np.array([0., 1., 2.]),
        np.array([3., 4., 5.]), measure, measure,
    )
    counts = np.array([1, 2, 4, 1, 1])
    exposure = np.array([1., 3., 7., 6., 4.])
    np.testing.assert_allclose(density, np.sum(counts / exposure) / 5)
    np.testing.assert_allclose(sigma, np.sqrt(np.sum(counts / exposure**2)) / 5)


def test_nested_exceedance():
    from unittest.mock import patch
    from src.bubble_properties.statistics.exceedance_based_analysis import (
        exceedance_based_analysis,
    )
    from src.bubble_properties.statistics.histogram_concordance import interval_issue

    assert interval_issue(np.array([0, 1, 3]), np.array([4, 2, 5])) is None
    assert interval_issue(np.array([0, 1, 5]), np.array([4, 2, 6])) is not None

    # Two identical acquisitions nested inside the wider one.
    sizes = [np.array([10., 100.]), 10.**np.array([0., 1.5, 3.]),
             np.array([10., 100.])]
    sample = dict(Depth=np.ones(3), Area=np.array([2., 1., 2.]), px2m=np.ones(3))
    with patch(exceedance_based_analysis.__module__ + '.minsearch',
               side_effect=StopIteration) as fit:
        with np.testing.assert_raises(StopIteration):
            exceedance_based_analysis(sizes, sample, {'minsearch': 'simplex'},
                                      '.', 1, '1', ['3Dstereo']*3, nbins=4)
    data = fit.call_args.args[1]
    # Counts [1, 5, 1] over areas [1, 5, 1] give equal contributions.
    np.testing.assert_allclose(data['y'], [1., 2/3, 1/3])
    np.testing.assert_allclose(data['sigma'][1], np.sqrt((1/3)**2*1.2 + (2/3)**2)/3)
