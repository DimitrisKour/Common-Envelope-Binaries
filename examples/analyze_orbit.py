"""Plot one or more saved inspirals, their waveforms and LISA sensitivity."""
import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from common_envelope.analysis import analyze
from common_envelope.plotting import rcparams


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("orbits", type=Path, nargs="+", help="Runner .npz or trusted thesis archive .pkl")
    parser.add_argument("--plots", nargs="+", choices=("orbit", "waveform", "spectrum", "sensitivity", "snr-grid", "diagnostics"),
                        default=["orbit", "waveform", "sensitivity"])
    parser.add_argument("--distance", type=float, default=7, help="Source distance in kpc")
    parser.add_argument("--dt", type=float, default=5, help="Waveform sampling interval in seconds")
    parser.add_argument("--fft-convention", choices=("physical", "thesis"), default="physical",
                        help="Window before padding and use a continuous FFT, or reproduce the thesis FFT")
    parser.add_argument("--taper-cycles", type=float,
                        help="Terminal GW periods per Tukey edge (default 3, physical FFT only)")
    parser.add_argument("--frequency-range", type=float, nargs=2, metavar=("MIN", "MAX"),
                        help="Frequency range in Hz for the sensitivity plot")
    parser.add_argument("--phi", type=float, default=0, help="Observer azimuth in radians")
    parser.add_argument("--theta", type=float, default=np.pi / 2, help="Observer inclination in radians")
    parser.add_argument("--require-endpoint", action="store_true", help="Analyze completed event runs only")
    parser.add_argument("--snr-table", action="store_true", help="Save per-case SNR and run settings to snr.csv")
    parser.add_argument("--output", type=Path, default=Path("runs/figures"))
    args = parser.parse_args()
    if not all(np.isfinite(v) and v > 0 for v in (args.dt, args.distance)):
        parser.error("--dt and --distance must be finite and positive")
    if args.snr_table and set(args.plots) == {"diagnostics"}:
        parser.error("--snr-table requires at least one waveform or orbit plot")
    if args.taper_cycles is not None:
        if args.fft_convention == "thesis" or not np.isfinite(args.taper_cycles) or args.taper_cycles < 0:
            parser.error("--taper-cycles requires a nonnegative finite value and the physical FFT")
    if args.frequency_range:
        low, high = args.frequency_range
        if not (0 < low < high and np.isfinite(high)):
            parser.error("--frequency-range needs two increasing positive frequencies")
    with plt.rc_context({**rcparams, "text.usetex": False, "font.serif": ["cmr10", "DejaVu Serif"],
                         "mathtext.fontset": "cm", "axes.formatter.use_mathtext": True}):
        analyze(args.orbits, set(args.plots), args.output, args.distance, args.dt, args.phi, args.theta,
                convention=args.fft_convention, frequency_range=args.frequency_range, taper_cycles=args.taper_cycles,
                snr_table=args.snr_table,
                require_endpoint=args.require_endpoint)


if __name__ == "__main__":
    main()
