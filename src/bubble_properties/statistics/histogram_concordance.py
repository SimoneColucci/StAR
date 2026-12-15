"""Decide whether acquisitions can share a particle size histogram."""

import numpy as np
from scipy.stats import binomtest


DENSITY_RATIO_TOLERANCE = (0.80, 1.25)
DENSITY_RATIO_CONFIDENCE = 0.95


def sampling_measures(sample, sizes, is_stereo):
    total = (np.asarray(sample['Depth']) * np.asarray(sample['Area'])
             * np.asarray(sample['px2m'])**2)
    if is_stereo:
        # Reconstructed volumes have no measured sample depth.
        return total, total

    matrix = total - np.array([values.sum() for values in sizes])
    if np.any(~np.isfinite(matrix) | (matrix <= 0)):
        raise ValueError(
            'The matrix area or volume must be finite and strictly positive. '
            'Check crop area, pixel size, depth and total particle area or volume.'
        )
    return total, matrix


def interval_issue(minima, maxima):
    """Check ranges already sorted by their minimum."""
    if np.any(minima[1:] > maxima[:-1]):
        return 'no shared size interval (a positive gap)'
    if np.any((minima[1:] == minima[:-1]) | (maxima[1:] <= maxima[:-1])):
        return 'nested size intervals or identical range endpoints'
    if len(minima) > 2 and np.any(minima[1:] == maxima[:-1]):
        return 'touching endpoints in a group with more than two acquisitions'
    return None


def density_ratio_interval(counts, measure):
    """Exact conditional interval for the first density divided by the second."""
    numerator, denominator = map(int, counts)
    if numerator + denominator == 0:
        return None

    estimate = ((numerator / measure[0]) / (denominator / measure[1])
                if denominator else np.inf)
    interval = binomtest(numerator, numerator + denominator).proportion_ci(
        confidence_level=DENSITY_RATIO_CONFIDENCE, method='exact',
    )
    scale = measure[1] / measure[0]
    lower = scale * interval.low / (1 - interval.low)
    upper = scale * interval.high / (1 - interval.high) if interval.high < 1 else np.inf
    return estimate, lower, upper


def compare_acquisitions(sizes, measure, filenames, px2m, unit):
    lower, upper = DENSITY_RATIO_TOLERANCE
    # Pixel size identifies magnification. Break ties by the observed minimum.
    high, low = sorted(range(2), key=lambda j: (px2m[j], sizes[j].min()))
    left = max(values.min() for values in sizes)
    right = min(values.max() for values in sizes)
    counts = [np.count_nonzero((sizes[j] >= left) & (sizes[j] < right))
              for j in (high, low)]
    interval = density_ratio_interval(counts, measure[[high, low]])
    details = (
        f'Shared size interval {left:.6g} to {right:.6g} {unit}. '
        f'High/low ratio ({filenames[high]} / {filenames[low]}). '
        f'Counts: {counts[0]} / {counts[1]}.'
    )
    if interval is None:
        caption = 'Concordance unavailable: both shared counts are zero'
        return caption + '. ' + details, caption

    ratio, ci_low, ci_high = interval
    interval_text = (f'R (high/low) = {ratio:.6g} '
                     f'({DENSITY_RATIO_CONFIDENCE:.2%} CI {ci_low:.6g} to {ci_high:.6g})')
    details += (f' {interval_text}. '
                f'Tolerance: [{lower:.6g}, {upper:.6g}].')
    if lower <= ci_low and ci_high <= upper:
        outcome = 'Density concordance'
    elif ci_high < lower or ci_low > upper:
        outcome = 'Density discordance'
    else:
        outcome = 'Inconclusive density comparison'
    return f'{outcome}. {details}', f'{outcome}\n{interval_text}'
