"""Plot one or more saved inspirals, their waveforms and LISA sensitivity."""
import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from common_envelope.analysis import analyze


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("orbits", type=Path, nargs="+", help="Runner .npz or trusted thesis archive .pkl")
    parser.add_argument("--plots", nargs="+", choices=("orbit", "waveform", "spectrum", "sensitivity", "snr-grid", "diagnostics"),
                        default=["orbit", "waveform", "sensitivity"])
    parser.add_argument("--distance", type=float, default=7, help="Source distance in kpc")
    parser.add_argument("--dt", type=float, default=5, help="Waveform sampling interval in seconds")
    parser.add_argument("--phi", type=float, default=0, help="Observer azimuth in radians")
    parser.add_argument("--theta", type=float, default=np.pi / 2, help="Observer inclination in radians")
    parser.add_argument("--output", type=Path, default=Path("runs/figures"))
    args = parser.parse_args()
    if not all(np.isfinite(v) and v > 0 for v in (args.dt, args.distance)):
        parser.error("--dt and --distance must be finite and positive")
    with plt.rc_context({"text.usetex": False, "font.size": 11, "axes.grid": False}):
        analyze(args.orbits, set(args.plots), args.output, args.distance, args.dt, args.phi, args.theta)


if __name__ == "__main__":
    main()
