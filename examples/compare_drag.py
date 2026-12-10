"""Compare the original circular-orbit GDF diagnostic for an MS star and a giant."""
import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from common_envelope.catalogue import load_star
from common_envelope.constants import G
from common_envelope.diagnostics import R_WD
from common_envelope.internal_structure import compute_cs
from common_envelope.plotting import plot_F_comparison


def circular_drag(m1, m2, radius, companion_radius, density, sound_speed):
    r = np.linspace(companion_radius, radius, 10_000)
    speed = np.sqrt(G * (m1 + m2) / r)
    mach = speed / sound_speed(r)
    ratio = 2 * r / np.maximum(G * m2 / speed**2, companion_radius)
    scale = 2 * np.pi * G**2 * m2 * density(r) / speed**2
    sub = mach < 1
    log_factor = np.empty_like(r)
    log_factor[sub] = np.log((1 + mach[sub]) / (1 - mach[sub]) * np.exp(-2 * mach[sub]))
    log_factor[~sub] = np.log(ratio[~sub]**2 - ratio[~sub]**2 / mach[~sub]**2)
    return r, scale * log_factor


def profile_args(model):
    _, mass, radius, _, _, enclosed, _, density, temperature, _ = load_star(model)
    return mass, radius, enclosed, density, lambda r: compute_cs(r, temperature)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mass", choices=("1", "3", "5", "10"), default="1")
    parser.add_argument("--output", type=Path, default=Path("runs/drag.pdf"))
    args = parser.parse_args()
    plot_F_comparison(*profile_args("ms" + args.mass), *profile_args("rg" + args.mass),
                      1, R_WD(1), F=circular_drag, type="GDF", mass_string=args.mass)
    args.output.parent.mkdir(exist_ok=True, parents=True)
    plt.savefig(args.output, bbox_inches="tight")


if __name__ == "__main__":
    main()
