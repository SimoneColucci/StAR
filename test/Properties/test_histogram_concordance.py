"""Regression tests for the Properties workflow and density fits."""

import io
import sys
import tempfile
import unittest
from contextlib import redirect_stdout
from pathlib import Path
from unittest.mock import patch

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))

from src.run_bubble_properties import _analysis_groups, run_bubble_properties
from src.bubble_properties.statistics.density_based_analysis import _combine_histograms
from src.bubble_properties.statistics.distributions import exponential_density
from src.bubble_properties.statistics.minsearch import minsearch
from src.bubble_properties.statistics.histogram_concordance import (
    compare_acquisitions, density_ratio_interval,
)


class ConcordanceTests(unittest.TestCase):
    def test_exact_ratio_interval_and_zero_counts(self):
        measure = np.array([1., 9.])
        ratio, lower, upper = density_ratio_interval([200, 1800], measure)
        self.assertAlmostEqual(ratio, 1)
        self.assertLessEqual(.8, lower)
        self.assertLessEqual(upper, 1.25)
        self.assertEqual(density_ratio_interval([0, 100], measure)[:2], (0, 0))
        ratio, _, upper = density_ratio_interval([100, 0], measure)
        self.assertTrue(np.isinf(ratio) and np.isinf(upper))
        self.assertIsNone(density_ratio_interval([0, 0], measure))

    def test_concordance_discordance_and_inconclusive_results(self):
        names = ['high.csv', 'low.csv']
        for high, low, label in [
            (1000, 1000, 'Density concordance'),
            (400, 1000, 'Density discordance'),
            (10, 10, 'Inconclusive'),
        ]:
            with self.subTest(label=label):
                sizes = [np.r_[1, np.full(high, 3), 4],
                         np.r_[2, np.full(low - 1, 3), 5]]
                message, caption = compare_acquisitions(
                    sizes, np.ones(2), names, np.array([1e-6, 2e-6]),
                    'm²',
                )
                self.assertIn(label, caption)
                self.assertIn("CI", caption)
                self.assertIn(label, message)
                self.assertIn('high.csv / low.csv', message)

    def test_pooling_counts_and_propagating_variance(self):
        sizes = [np.array([0., .5, 1.5, 2.]), np.array([1., 1.5, 2.5, 3.])]
        density, sigma = _combine_histograms(
            sizes, np.array([0., 3.]), np.array([0., 1.]), np.array([2., 3.]),
            np.array([3., 9.]), np.array([2., 6.]),
        )
        expected = 2/2 + 3/8 + 2/6
        variance = 2/2**2 + 3/8**2 + 2/6**2
        np.testing.assert_allclose(density, [expected/3])
        np.testing.assert_allclose(sigma, [np.sqrt(variance)/3])

    def test_gap_and_nested_ranges_expand_groups(self):
        for other, reason in [
            ([8., 9., 10.], 'gap'),
            ([4.001, 5., 6.], 'positive gap'),
            ([2., 2.5, 3.], 'nested'),
            ([2., 3., 4.], 'identical range endpoints'),
        ]:
            with self.subTest(reason=reason), tempfile.TemporaryDirectory() as directory:
                metadata = write_pair(Path(directory), [np.array([1., 2., 4.]), np.array(other)],
                                      np.array([10., 10.]), reason)
                log = io.StringIO()
                with redirect_stdout(log):
                    groups = list(_analysis_groups(*metadata[:2]))
                self.assertEqual([group[1] for group in groups],
                                 [['measurementsTable_high_001.csv'],
                                  ['measurementsTable_low_002.csv']])
                self.assertTrue(all(group[-2] for group in groups))
                self.assertIn(reason, log.getvalue())

    def test_touching_ranges_combine_for_density_and_exceedance(self):
        sizes = [np.array([0., .5, 1.]), np.array([1., 1.5, 2.])]
        density, sigma = _combine_histograms(
            sizes, np.array([0., 2.]), np.array([0., 1.]), np.array([1., 2.]),
            np.array([3., 9.]), np.array([2., 6.]),
        )
        # The boundary belongs to the right-hand interval.
        np.testing.assert_allclose(density, [(2/2 + 3/6)/2])
        np.testing.assert_allclose(sigma, [np.sqrt(2/2**2 + 3/6**2)/2])
        with tempfile.TemporaryDirectory() as directory:
            folder = Path(directory)
            areas = [np.geomspace(1e-9, 1e-8, 80), np.geomspace(1e-8, 1e-7, 100)]
            metadata = write_pair(folder, areas, np.array([1e-5, 2e-5]), 'Touching')
            log = io.StringIO()
            with redirect_stdout(log), patch('src.run_bubble_properties.compare_acquisitions',
                                             side_effect=AssertionError('Unexpected concordance test')):
                run_bubble_properties(*metadata)
            self.assertIn('Combined fit at a shared boundary', log.getvalue())
            for fit in ('Density', 'Exceedance'):
                tables = list((folder / 'Statistics').glob(f'{fit}BasedFitting_*.csv'))
                self.assertEqual([path.name for path in tables], [f'{fit}BasedFitting_1_2.csv'])


    def test_discordance_is_reported_in_the_combined_fit(self):
        with tempfile.TemporaryDirectory() as directory:
            folder = Path(directory)
            areas = [np.geomspace(1e-9, 1e-8, 80), np.geomspace(4e-9, 1e-7, 100)]
            metadata = write_pair(folder, areas, np.array([1e-5, 2e-4]), 'Discordant')
            log = io.StringIO()
            with (redirect_stdout(log),
                  patch('matplotlib.figure.Figure.savefig', autospec=True) as save,
                  patch('src.run_bubble_properties.bubble_properties')):
                titles = []

                def capture_title(figure, *args, **kwargs):
                    titles.append(figure._suptitle.get_text())

                save.side_effect = capture_title
                run_bubble_properties(*metadata)
            self.assertIn('Histograms combined. Density discordance', log.getvalue())
            self.assertEqual(len(titles), 2)
            for title in titles:
                self.assertIn('Density discordance', title)
                self.assertIn('95.00% CI', title)

    def test_exponential_amplitude_can_exceed_tallest_bin(self):
        x = np.linspace(-9, -7, 15)
        density = exponential_density([4e7, -8], x)
        self.assertLess(density.max(), 4e7)
        data = {'x': x, 'y': density, 'sigma': np.full_like(x, 1e6)}
        bounds = {'low_bound': [-9, 1e-10], 'high_bound': [-7, 1.]}
        for method in ('simplex', 'fmincon'):
            with self.subTest(method=method):
                fit, _ = minsearch(bounds, data, 'Exponential', 'Density', method)
                np.testing.assert_allclose(fit, [4e7, -8], rtol=2e-5)


def write_pair(folder, areas, matrix, label):
    folder.mkdir(parents=True, exist_ok=True)
    names = ['measurementsTable_high_001.csv', 'measurementsTable_low_002.csv']
    px2m = np.array([1e-6, 2e-6])
    total = matrix + np.array([values.sum() for values in areas])
    crop_area = total / px2m**2
    for name, values in zip(names, areas):
        pd.DataFrame({'EquivDiameter': np.sqrt(4*values/np.pi)}).to_csv(folder / name, index=False)
    pd.DataFrame({
        'file': names, 'type': '2D', 'px2m': px2m,
        'crop_area': crop_area, 'matrix_area_m2': matrix,
    }).to_csv(folder / 'Sample.csv', index=False)
    return (
        {'input_dir': str(folder), 'output_dir': str(folder), 'input_file': [names],
         'type': [['2D', '2D']], 'group_names': [label]},
        {'px2m': [px2m.tolist()], 'crop_area': [crop_area.tolist()]},
        {'minsearch': 'simplex'},
    )


if __name__ == '__main__':
    unittest.main()
