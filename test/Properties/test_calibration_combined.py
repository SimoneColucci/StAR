"""Compare simulated fitting errors with the density ratio and its confidence interval."""

from contextlib import redirect_stdout
from os import devnull

from test_properties_combined import (
    HERE, experiment_families, fit_density, np, pd, plt,
)
from src.bubble_properties.statistics.histogram_concordance import density_ratio_interval


COLORS = {'High': '#23669a', 'Low': '#b14d2c'}
AREA_RATIO = 10
OVERLAP_DENOMINATORS = (3, 4, 5)
TRUE_DENSITY = 4e7
SCALE = 1e-8
SIZE_BOUNDS = np.array([.08, 4.]) * SCALE


def acquisition_limits(denominator):
    outer = np.log10(SIZE_BOUNDS)
    center = np.log10(np.sqrt(.45 * 1.3) * SCALE)
    # The wider acquisition spans its outer section plus half of the overlap.
    width = max(center - outer[0], outer[1] - center) / (denominator - .5)
    left, right = 10 ** (center + np.array([-.5, .5]) * width)
    return np.array([[SIZE_BOUNDS[0], right], [left, SIZE_BOUNDS[1]]])


def sample_acquisitions(distribution, matrix, limits, probabilities, rng):
    left, right = limits[1, 0], limits[0, 1]
    sizes = []
    for area, bounds, probability in zip(matrix, limits, probabilities):
        low_cdf, high_cdf = distribution.cdf(bounds)
        count = rng.poisson(area * TRUE_DENSITY * (high_cdf - low_cdf))
        sample = distribution.ppf(rng.uniform(low_cdf, high_cdf, count))
        shared = (sample >= left) & (sample < right)
        sizes.append(sample[~shared | (rng.random(count) < probability)])
    return sizes


def simulate(split, seeds):
    grid = np.linspace(*np.log10(SIZE_BOUNDS), 500)
    records = []
    for seed in seeds:
        rng = np.random.default_rng(seed)
        for family, distribution, density_function, truth, fit_name in experiment_families(
                TRUE_DENSITY, SCALE):
            expected = density_function(truth, grid)
            for denominator in OVERLAP_DENOMINATORS:
                limits = acquisition_limits(denominator)
                for loss in COLORS:
                    matrix = rng.uniform(.7, 1.3) * 1e-4 * np.array([1., AREA_RATIO])
                    retained = rng.uniform(.45, 1.)
                    probabilities = {'High': (retained, 1.), 'Low': (1., retained)}[loss]
                    sizes = sample_acquisitions(distribution, matrix, limits, probabilities, rng)
                    curve, _, _ = fit_density(
                        sizes, matrix, density_function, fit_name, grid,
                    )
                    minimum = max(sample.min() for sample in sizes)
                    maximum = min(sample.max() for sample in sizes)
                    counts = [np.count_nonzero((sample >= minimum) & (sample < maximum))
                              for sample in sizes]
                    ratio, lower, upper = density_ratio_interval(counts, matrix)
                    records.append(dict(
                        split=split, seed=seed, family=family, overlap=f'1/{denominator}',
                        overlap_log_width=np.log10(maximum / minimum),
                        observed_overlap_fraction=np.log10(maximum / minimum) /
                        max(np.log10(sample.max() / sample.min()) for sample in sizes),
                        low_high_area_ratio=AREA_RATIO, matrix_area_high=matrix[0],
                        matrix_area_low=matrix[1], loss=loss,
                        removed_percent_high=100 * (1 - probabilities[0]),
                        removed_percent_low=100 * (1 - probabilities[1]),
                        high_count=counts[0], low_count=counts[1],
                        ratio_high_low=ratio, ci95_lower=lower, ci95_upper=upper,
                        error_percent=100 * np.linalg.norm(curve - expected) / np.linalg.norm(expected),
                    ))
    return pd.DataFrame(records)


def plot(calibration, validation):
    fig, axes = plt.subplots(len(OVERLAP_DENOMINATORS), 1, figsize=(9, 10),
                             sharex=True, sharey=True, layout='constrained')
    for ax, denominator in zip(axes, OVERLAP_DENOMINATORS):
        overlap = f'1/{denominator}'
        cal_subset = calibration.loc[calibration.overlap.eq(overlap)]
        val_subset = validation.loc[validation.overlap.eq(overlap)]
        ax.axvline(1, color='#4c5664', linestyle='--', linewidth=1)

        for loss, color in COLORS.items():
            subset = cal_subset[cal_subset.loss == loss]
            ax.hlines(subset.error_percent, subset.ci95_lower, subset.ci95_upper,
                      color=color, alpha=.13, linewidth=.8)
            ax.scatter(subset.ratio_high_low, subset.error_percent, color=color, alpha=.38,
                       s=14, label=f'{loss} magnification loss')

        ax.hlines(val_subset.error_percent, val_subset.ci95_lower, val_subset.ci95_upper,
                  color='#18212b', alpha=.3, linewidth=.8)
        ax.scatter(val_subset.ratio_high_low, val_subset.error_percent, color='#18212b',
                   s=20, label='Validation', zorder=4)
        ax.set(xscale='linear', title=f'Shared width · 1/{denominator}', ylim=(0, None))

    first_blue = calibration.loc[calibration.loss.eq('High'), 'ratio_high_low'].min()
    axes[0].set_xlim(left=min(first_blue, validation.ratio_high_low.min()))
    axes[0].xaxis.set_major_formatter('{x:g}')

    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc='outside lower center', ncol=3, frameon=False, fontsize=9)
    axes[-1].set_xlabel('R (high/low)')
    fig.supylabel('Relative error (%)')
    fig.savefig(HERE / 'calibration.png', dpi=160)
    plt.close(fig)


def main():
    with open(devnull, 'w') as quiet, redirect_stdout(quiet):
        calibration = simulate('calibration', range(1000, 1008))
        validation = simulate('validation', range(2000, 2004))

    simulations = pd.concat([calibration, validation], ignore_index=True)
    simulations.rename(columns={
        'removed_percent_high': 'lost_percent_high',
        'removed_percent_low': 'lost_percent_low',
    }).to_csv(HERE / 'Fitting_error_simulations.csv', index=False)
    plot(calibration, validation)

    print(f'Calibration: {len(calibration)} fits. Independent validation: {len(validation)} fits.')


if __name__ == '__main__':
    main()
