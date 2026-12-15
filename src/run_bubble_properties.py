"""
Main runner for bubble properties analysis.
Equivalent of the MATLAB runBubbleProperties.m
"""

import os
import re
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

from .bubble_properties.check_input import check_input_properties
from .bubble_properties.bubble_properties import bubble_properties
from .bubble_properties.fractal_index import fractal_index
from .bubble_properties.statistics.histogram_concordance import (
    compare_acquisitions, interval_issue, sampling_measures,
)


def _load_equiv_diameter(filepath):
    """
    Load the ``EquivDiameter`` column from a CSV measurements file.
    """
    ext = os.path.splitext(filepath)[1].lower()
    if ext != '.csv':
        raise ValueError(f"Unsupported file format: '{ext}'. Use .csv")
    df = pd.read_csv(filepath)
    return df['EquivDiameter'].values.astype(float)


def _analysis_groups(measure_data, sample):
    """Load each acquisition once and expand incompatible groups before fitting."""
    for i, filenames in enumerate(measure_data['input_file']):
        types = measure_data['type'][i]
        metadata = {
            'Depth': np.array([sample['D'][i][j] if t == '3D' else 1.0
                               for j, t in enumerate(types)]),
            'Area': np.asarray(sample['crop_area'][i]),
            'px2m': np.asarray(sample['px2m'][i]),
        }
        diameters = [_load_equiv_diameter(os.path.join(measure_data['input_dir'], name))
                     for name in filenames]
        sizes = [(np.pi / 4) * d**2 if t == '2D' else (np.pi / 6) * d**3
                 for t, d in zip(types, diameters)]
        positive = []
        for name, values in zip(filenames, sizes):
            nonzero = values[values > 0]
            if (np.any(~np.isfinite(values)) or np.any(values < 0)
                    or nonzero.size == 0 or nonzero.min() == nonzero.max()):
                raise ValueError(f'{name}: at least two distinct positive particle sizes '
                                 'and finite measurements are required.')
            positive.append(nonzero)

        split = False
        diagnostic = None
        group_names = measure_data.get('group_names')
        group_name = (group_names[i] if group_names else None) or f'Group {i + 1}'
        if len(filenames) > 1:
            if len(set(types)) != 1:
                raise ValueError(f'{group_name}: cannot combine different measurement types.')
            minima = np.array([values.min() for values in positive])
            maxima = np.array([values.max() for values in positive])
            order = np.argsort(minima)
            issue = interval_issue(minima[order], maxima[order])
            if issue:
                split = True
                print(f'Warning: {group_name}: histograms analysed separately '
                      f'({", ".join(filenames)}). Reason: {issue}.')
            elif len(filenames) == 2:
                _, measure = sampling_measures(metadata, positive, types[0] == '3Dstereo')
                unit = 'm²' if types[0] == '2D' else 'm³'
                if minima[order[1]] == maxima[order[0]]:
                    boundary = minima[order[1]]
                    diagnostic = 'Shared boundary. Concordance could not be assessed.'
                    print(f'{group_name}: Combined fit at a shared boundary '
                          f'({boundary:.6g} {unit}, {filenames[order[0]]} / '
                          f'{filenames[order[1]]}). Concordance could not be assessed.')
                else:
                    details, diagnostic = compare_acquisitions(
                        positive, measure, filenames, metadata['px2m'], unit,
                    )
                    print(f'{group_name}: Histograms combined. {details}')

        selections = [[j] for j in range(len(filenames))] if split else [list(range(len(filenames)))]
        for indices in selections:
            names = [filenames[j] for j in indices]
            label = f'{group_name} / {names[0]}' if split else group_name
            yield (i, names, [types[j] for j in indices],
                   {key: values[indices] for key, values in metadata.items()},
                   [diameters[j] for j in indices], [sizes[j] for j in indices],
                   label, split, diagnostic)


def run_bubble_properties(measure_data, sample, method):
    """
    Run the full bubble-properties analysis pipeline.

    Parameters
    ----------
    measure_data : dict
        input_dir, output_dir, input_file (list of list of str),
        type (list of list of str).
        Optionally nbins_density / nbins_exceedance (list of int, one per
        group) setting the bin-edge grid size of each analysis
        (defaults 16 and 22).
    sample : dict
        px2m, crop_area (list of list of float).
        Optionally D (list of list of float) for 3-D measurements.
    method : dict
        minsearch : str ('fmincon' or 'simplex').
        fractal_index : bool, optional. When true the Otsuki (1998) fractal
        index is also computed for each group.
        fractal_callback : callable, optional. When provided the fractal
        index runs in interactive mode (GUI); otherwise automatic (CLI).
    """
    check_input_properties(measure_data, sample, method)
    do_fractal = bool(method.get('fractal_index'))
    fractal_callback = method.get('fractal_callback')
    fractal_rows = []

    # ---- Create output directories ------------------------------------------
    rd = measure_data['output_dir']
    os.makedirs(rd, exist_ok=True)
    rd_stat = os.path.join(rd, 'Statistics')
    os.makedirs(rd_stat, exist_ok=True)

    groups = list(_analysis_groups(measure_data, sample))
    used_names = set()
    for figure_index, group in enumerate(groups, 1):
        i, filenames, mtype, sample_new, equiv_diams, bubble_dim, group_name, split, diagnostic = group
        for filename in filenames:
            print(f'\nStatistical analysis of {filename}\n')

        numbers = [re.findall(r'\d+', os.path.basename(name)) for name in filenames]
        num_str = '_'.join(str(int(parts[-1])) if parts else str(j)
                           for j, parts in enumerate(numbers))
        if split:
            stem = os.path.splitext(os.path.basename(filenames[0]))[0]
            safe_stem = re.sub(r'[^a-zA-Z0-9._-]+', '_', stem)
            num_str = f'{num_str}_{safe_stem}'
        if num_str in used_names:
            base = num_str
            suffix = figure_index
            while num_str in used_names:
                num_str = f'{base}_group_{suffix}'
                suffix += 1
        used_names.add(num_str)

        density_bins = measure_data.get('nbins_density')
        exceedance_bins = measure_data.get('nbins_exceedance')
        bubble_properties(
            bubble_dim, sample_new, method, rd_stat, figure_index, num_str, mtype,
            density_bins[i] if density_bins is not None else 16,
            exceedance_bins[i] if exceedance_bins is not None else 22,
        )

        fig_name = os.path.join(rd_stat, f'Statistics_{num_str}.png')
        figure = plt.figure(figure_index)
        if diagnostic or split:
            figure.suptitle(f'{group_name}\n{diagnostic}' if diagnostic else group_name)
        plt.tight_layout()
        plt.savefig(fig_name, dpi=150, bbox_inches='tight')

        best_fig = plt.figure(-figure_index)
        if diagnostic or split:
            best_fig.suptitle(f'{group_name}\n{diagnostic}' if diagnostic else group_name)
        best_fig.tight_layout()
        best_fig.savefig(os.path.join(rd_stat, f'Statistics_best_fit_{num_str}.png'),
                         dpi=150, bbox_inches='tight')

        # ---- Fractal index (Otsuki, 1998) - optional --------------------
        if do_fractal:
            fractal_rows.append(fractal_index(
                equiv_diams, sample_new['Area'], sample_new['px2m'],
                group_name, num_str, rd_stat,
                interactive_callback=fractal_callback))

    # ---- Fractal index summary ---------------------------------------------
    if do_fractal and fractal_rows:
        fi_df = pd.DataFrame(fractal_rows,
                             columns=['group', 'alpha', 'beta', 'R2', 'Dc'])
        fi_csv = os.path.join(rd_stat, 'FractalIndex.csv')
        fi_df.to_csv(fi_csv, index=False)

    plt.close('all')
    print('\nDone. Results saved to:', rd_stat)
