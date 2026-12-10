"""Reproduce the critical-separation plots for three white dwarf masses."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from common_envelope.mass_transfer import (
    critical_separations_for_mwd, plot_critical_separation, plot_critical_separation_single,
)
from common_envelope.plotting import FigureSaver


def main():
    directory = "runs/critical-separations"
    saver = FigureSaver()
    wd_masses = [0.5, 1.0, 1.44]
    grid = np.linspace(0.1, 10.0, 1000)
    curves = [critical_separations_for_mwd(mass, grid) for mass in wd_masses]
    companion_masses, separations, _ = zip(*curves)

    with plt.rc_context({"text.usetex": False}):
        fig = plot_critical_separation(wd_masses, companion_masses, separations)
        saver.save_last_figure(directory)
        plt.close(fig)
        for wd_mass, (masses, distances, _) in zip(wd_masses, curves):
            fig = plot_critical_separation_single(wd_mass, masses, distances)
            saver.save_last_figure(directory)
            plt.close(fig)


if __name__ == "__main__":
    main()
