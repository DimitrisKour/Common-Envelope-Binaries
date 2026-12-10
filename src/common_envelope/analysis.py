"""Figures from saved orbit samples in the thesis units and LISA conventions."""
import matplotlib.pyplot as plt
import numpy as np

from .catalogue import CASES
from .orbits import read_orbit
from .paths import LISA_NOISE
from .waveforms import R, SNR, h, snr_grids


def save(fig, directory, name):
    for extension in ("png", "pdf"):
        fig.savefig(directory / f"{name}.{extension}", dpi=180, bbox_inches="tight")
    plt.close(fig)


def analyze(paths, plots, directory, distance, dt, phi, theta):
    directory.mkdir(parents=True, exist_ok=True)
    if "diagnostics" in plots:
        from .solver_comparison import compare_solvers
        compare_solvers([read_orbit(path) for path in paths], directory / "diagnostics")
        plots = plots - {"diagnostics"}
        if not plots:
            return
    colors = ("#20648a", "#b94d48", "#388263", "#78499c", "#ad7815")
    fig_axes = {name: plt.subplots(figsize=(7, 5), layout="constrained")
                for name in plots if name != "snr-grid"}
    masses, snrs = [], []
    for index, path in enumerate(paths):
        orbit, meta = read_orbit(path)
        time, radius, phase, _, _ = orbit
        case = CASES[meta["case"]]
        tides = "with tides" if case.tides else "no tides"
        label = f"{case.model.upper()}, {tides} ({meta['solver'].upper()})"
        if case.name.startswith(("extra-", "light-", "trial-")) or case.eccentricity:
            label = f"{case.name} ({meta['solver'].upper()})"
        style = dict(label=label, color=colors[index % len(colors)], linewidth=1.1)
        if "orbit" in plots:
            ax = fig_axes["orbit"][1]
            ax.plot(radius * np.cos(phase), radius * np.sin(phase), **style)
            ax.set_aspect("equal", adjustable="box")
            ax.set(xlabel=r"$x$ [$R_\odot$]", ylabel=r"$y$ [$R_\odot$]", title="Relative orbit")
        if plots == {"orbit"}:
            continue
        if len(time) < 2 or int(time[-1] * 86400 / dt) < 2:
            raise ValueError(f"{path}: orbit is too short for waveform sampling at {dt:g} s")
        t, plus, cross, f, hp, hx = h(*orbit, meta["m1"], meta["m2"], distance, phi, theta, dt=dt)
        snrs.append(SNR(f, hp, hx, distance))
        m1, m2 = meta["m1"], meta["m2"]
        masses.append((m1 * m2)**(3/5) / (m1 + m2)**(1/5))
        if "waveform" in plots:
            ax = fig_axes["waveform"][1]
            ax.plot(t, plus, **style)
            ax.plot(t, cross, color=style["color"], linestyle=":", linewidth=0.8,
                    label=f"{label}, cross")
            ax.set(xlabel="Time [days]", ylabel="Strain", title="Gravitational-wave polarizations")
        if "spectrum" in plots:
            ax = fig_axes["spectrum"][1]
            ax.loglog(f[1:], hp[1:], **style)
            ax.loglog(f[1:], hx[1:], color=style["color"], linestyle=":", linewidth=0.8,
                      label=f"{label}, cross")
            ax.set(xlabel="Frequency [Hz]", ylabel="Fourier amplitude [Hz$^{-1}$]",
                   title="Gravitational-wave spectrum")
        if "sensitivity" in plots:
            hc = 2 * f * np.sqrt(R(f) * (hp**2 + hx**2))
            positive = (f > 0) & (hc > 0)
            fig_axes["sensitivity"][1].loglog(f[positive], hc[positive], **style)
    if "sensitivity" in plots:
        f_noise, psd = np.loadtxt(LISA_NOISE, unpack=True)
        ax = fig_axes["sensitivity"][1]
        ax.loglog(f_noise, np.sqrt(f_noise * psd / 2), "--", color="#333333", label="LISA noise")
        ax.set(xlabel="Frequency [Hz]", ylabel="Characteristic strain",
               title=f"Gravitational-wave strain at {distance:g} kpc")
    if "snr-grid" in plots:
        if len(np.unique(masses)) < 2:
            raise ValueError("An SNR grid needs at least two distinct chirp masses.")
        order = np.argsort(masses)
        fig, _ = snr_grids(np.asarray(masses)[order], np.asarray(snrs)[order], d0=distance)
        save(fig, directory, "snr-grid")
    for name, (fig, ax) in fig_axes.items():
        ax.legend(fontsize=9, frameon=False)
        save(fig, directory, name)
