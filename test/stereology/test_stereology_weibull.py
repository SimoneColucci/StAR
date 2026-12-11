import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy.stats import weibull_min


from kolmogorov import add_distance_title, kolmogorov_distance


def main():
    sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
    from src.stereology.size_estimation_unit_radius import estimate_size

    rng = np.random.default_rng(1)
    n_sections = 2000
    shape = 1.5
    scale = 1.0
    # A plane intersects spheres with probability proportional to their radii.
    # For Weibull radii weighted by R, (R / scale)**shape follows
    # a unit-scale Gamma distribution with shape 1 + 1 / shape.
    transformed_radii = rng.gamma(shape=1 + 1 / shape, size=n_sections)
    radii = scale * transformed_radii**(1 / shape)
    relative_offsets = rng.uniform(0, 1, size=n_sections)
    areas = np.pi * radii**2 * (1 - relative_offsets**2)

    radii_est, cdf_est = estimate_size(areas, debias=True)
    radii_true = np.linspace(0, radii_est[-1], 500)
    distribution = weibull_min(c=shape, scale=scale)

    fig, ax_survival = plt.subplots(figsize=(7, 5))
    estimated_line, = ax_survival.step(
        np.r_[0, radii_est], np.r_[1, 1 - cdf_est], where="post", label="Estimate", color="tab:blue"
    )
    theoretical_line, = ax_survival.plot(
        radii_true, distribution.sf(radii_true), "--", label="Weibull", color="tab:red"
    )
    ax_survival.set(xlabel="Sphere radius", ylabel="Exceedance, S")
    ax_survival.legend()
    distance, radius = kolmogorov_distance(radii_est, cdf_est, distribution.sf)
    add_distance_title(
        ax_survival, distance, radius, estimated_line.get_color(), theoretical_line.get_color()
    )
    print(f"D = {distance:.4f} at radius {radius:.4g}")
    fig.tight_layout()
    fig.savefig(Path(__file__).resolve().with_suffix(".png"), dpi=150)
    plt.show()


if __name__ == "__main__":
    main()
