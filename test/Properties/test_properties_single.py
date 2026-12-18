"""Measure fit error as particles are removed from one acquisition."""

from contextlib import redirect_stdout
from os import devnull

from test_properties_combined import HERE, experiment_families, fit_density, np, pd, plt


REMOVAL_LEVELS = np.linspace(0, 20, 10)


def simulate():
    true_density, scale = 4e7, 1e-8
    matrix = np.array([1e-3])
    limits = np.array([.08, 4.]) * scale
    grid = np.linspace(*np.log10(limits), 500)
    records = []
    curves = {}
    expected_curves = {}

    for seed in range(3000, 3008):
        rng = np.random.default_rng(seed)
        for family, distribution, density_function, truth, fit_name in experiment_families(
                true_density, scale):
            lower, upper = distribution.cdf(limits)
            count = rng.poisson(matrix[0] * true_density * (upper - lower))
            particles = distribution.ppf(rng.uniform(lower, upper, count))
            expected = density_function(truth, grid)
            expected_curves[family] = expected
            random_order = rng.permutation(count)
            small = particles <= np.median(particles)
            # Remove randomly within the lower half first in the size-dependent scenario.
            small_first = np.concatenate((random_order[small[random_order]],
                                          random_order[~small[random_order]]))

            for loss, removal_order in [('Uniform', random_order), ('Small particles', small_first)]:
                for removed in REMOVAL_LEVELS:
                    kept = round(count * (100 - removed) / 100)
                    sizes = particles[np.sort(removal_order[count - kept:])]
                    curve, params, chi2 = fit_density([sizes], matrix, density_function, fit_name, grid)
                    curves.setdefault((family, loss, removed), []).append(curve)
                    records.append(dict(
                        family=family, seed=seed, loss=loss, removed_percent=removed,
                        initial_count=count, removed_count=count - kept,
                        fitted_number_density=params[0],
                        number_density_error_percent=100 * (params[0] / true_density - 1),
                        fitted_location=params[1], fitted_sigma=params[2] if len(params) == 3 else np.nan,
                        reduced_chi_square=chi2,
                        error_percent=100 * np.linalg.norm(curve - expected) / np.linalg.norm(expected),
                    ))
    return pd.DataFrame(records), grid, expected_curves, curves


def plot(results):
    fig, axes = plt.subplots(2, 2, figsize=(10, 7), sharex=True, sharey=True,
                             layout='constrained')
    for ax, (family, cases) in zip(axes.flat, results.groupby('family', sort=False)):
        for (loss, samples), color in zip(cases.groupby('loss', sort=False), ['#23669a', '#b14d2c']):
            grouped = samples.groupby('removed_percent')['error_percent']
            quantiles = grouped.quantile([.05, .5, .95]).unstack()
            ax.fill_between(quantiles.index, quantiles[.05], quantiles[.95], color=color, alpha=.17)
            ax.plot(quantiles.index, quantiles[.5], marker='o', color=color, label=loss)
        ax.set_title(family)
        ax.grid(axis='y', alpha=.2)
    axes[0, 0].set_xticks(REMOVAL_LEVELS, [f'{level:.2f}'.rstrip('0').rstrip('.')
                                    for level in REMOVAL_LEVELS])
    axes[0, 0].legend(frameon=False, title='Particle loss')
    fig.supxlabel('Particles lost (%)')
    fig.supylabel('Relative curve error (%)')
    fig.savefig(HERE / 'Fitting_error_single.png', dpi=160)
    plt.close(fig)


def plot_distributions(grid, expected_curves, curves):
    loss_modes = ('Uniform', 'Small particles')
    fig, axes = plt.subplots(len(expected_curves), len(loss_modes), figsize=(11, 12),
                             sharex=True, sharey='row', layout='constrained')
    colors = plt.cm.viridis(np.linspace(.1, .9, len(REMOVAL_LEVELS)))
    for row, (family, expected) in zip(axes, expected_curves.items()):
        for ax, loss in zip(row, loss_modes):
            ax.plot(grid, expected / 1e7, '--', color='#222c38', label='True density',
                    zorder=3)
            for removed, color in zip(REMOVAL_LEVELS, colors):
                median = np.median(curves[family, loss, removed], axis=0)
                percent = f'{removed:.2f}'.rstrip('0').rstrip('.')
                ax.plot(grid, median / 1e7, color=color, label=f'{percent}% lost')
            ax.set_title(f'{family} · {loss}')
            ax.set_ylim(bottom=0)
            ax.grid(axis='y', alpha=.2)
    handles, labels = axes[0, 0].get_legend_handles_labels()
    fig.legend(handles, labels, loc='outside upper center', ncol=6, frameon=False)
    fig.supxlabel('log₁₀ particle area (m²)')
    fig.supylabel('Number density (×10⁷ per m² of matrix per log₁₀ interval)')
    fig.savefig(HERE / 'Distributions_single.png', dpi=160)
    plt.close(fig)


def main():
    with open(devnull, 'w') as quiet, redirect_stdout(quiet):
        results, grid, expected_curves, curves = simulate()
    results.rename(columns={'removed_percent': 'lost_percent', 'removed_count': 'lost_count'}).to_csv(
        HERE / 'Fitting_single.csv', index=False,
    )
    plot(results)
    plot_distributions(grid, expected_curves, curves)
    print(f'Single-histogram experiment: {len(results)} fits.')


if __name__ == '__main__':
    main()
