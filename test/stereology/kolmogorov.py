import numpy as np
from matplotlib.offsetbox import AnchoredOffsetbox, HPacker, TextArea


def kolmogorov_distance(radii, estimated_cdf, theoretical_sf):
    """Return the largest exceedance gap and the radius where it occurs."""
    expected = theoretical_sf(radii)
    before_jump = 1 - np.r_[0, estimated_cdf[:-1]]
    after_jump = 1 - estimated_cdf
    gaps = np.maximum(np.abs(before_jump - expected),
                      np.abs(after_jump - expected))
    index = np.argmax(gaps)
    return gaps[index], radii[index]


def add_distance_title(ax, distance, radius, estimate_color, theoretical_color):
    """Match the two S symbols to their curves in the distance formula."""
    parts = [
        TextArea(r"$D = \sup_r |$", textprops={"size": 12}),
        TextArea(r"$S$", textprops={"size": 12, "color": estimate_color}),
        TextArea(r"$(r) - \,$", textprops={"size": 12}),
        TextArea(r"$S$", textprops={"size": 12, "color": theoretical_color}),
        TextArea(
            rf"$(r)| = {distance:.4f}$ (at radius {radius:.4g})",
            textprops={"size": 12},
        ),
    ]
    title = AnchoredOffsetbox(
        loc="lower center",
        child=HPacker(children=parts, align="baseline", pad=0, sep=0),
        bbox_to_anchor=(0.5, 1.02),
        bbox_transform=ax.transAxes,
        pad=0,
        borderpad=0,
        frameon=False,
    )
    ax.add_artist(title)
