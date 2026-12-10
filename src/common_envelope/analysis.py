"""Figures from saved orbit samples in the thesis units and LISA conventions."""
import csv
import matplotlib.pyplot as plt
import numpy as np

from .catalogue import CASES
from .orbits import read_orbit
from .lisa import SNR_BAND, characteristic_strain, noise_curve
from .waveforms import SNR, h, snr_grids


def save(fig, directory, name):
    for extension in ("png", "pdf"):
        fig.savefig(directory / f"{name}.{extension}", dpi=300, bbox_inches="tight")
    plt.close(fig)


def _plot_spectrum(ax, f, hc, style):
    """Retain extrema per log-frequency bin for rendering long spectra."""
    edges = np.unique(np.searchsorted(f, np.geomspace(f[1], f[-1], 2400)))
    if len(f) < 12000:
        indices = slice(1, None)
    else:
        indices = [1]
        for left, right in zip(edges[:-1], edges[1:]):
            band = hc[left:right]
            low = left + np.argmin(band)
            high = left + np.argmax(band)
            indices.extend(sorted((low, high)))
        indices.append(len(f) - 1)
    ax.loglog(f[indices], hc[indices], **style)


def analyze(paths, plots, directory, distance, dt, phi, theta, *, convention="physical", frequency_range=None, taper_cycles=None, snr_table=False, require_endpoint=False):
    directory.mkdir(parents=True, exist_ok=True)
    if "diagnostics" in plots:
        from .solver_comparison import compare_solvers
        compare_solvers([read_orbit(path) for path in paths], directory / "diagnostics")
        plots = plots - {"diagnostics"}
        if not plots:
            return
    colors = ("dodgerblue", "crimson", "darkorange", "mediumpurple", "seagreen")
    fig_axes = {name: plt.subplots(figsize=(6, 6) if name == "orbit" else (6, 5), layout="tight")
                for name in plots if name != "snr-grid"}
    masses, snrs, rows = [], [], []
    for index, path in enumerate(paths):
        orbit, meta = read_orbit(path)
        time, radius, phase, _, _ = orbit
        if require_endpoint:
            endpoint = meta.get("endpoint", {})
            if (not endpoint or meta.get("termination") != endpoint["event"]
                    or radius[-1] != endpoint["separation"] or len(time) < 2):
                raise ValueError(f"{path}: missing a completed, localized endpoint")
        case = CASES[meta["case"]]
        tides = "with tides" if case.tides else "no tides"
        label = f"{case.model.upper()}, {tides} ({meta['solver'].upper()})"
        if case.name.startswith(("extra-", "light-", "trial-")) or case.eccentricity:
            label = f"{case.name} ({meta['solver'].upper()})"
        style = dict(label=label, color=colors[index % len(colors)], linewidth=1.4)
        if "orbit" in plots:
            ax = fig_axes["orbit"][1]
            orbit_style = {"color": "black"} if len(paths) == 1 else style
            ax.plot(radius * np.cos(phase), radius * np.sin(phase), **orbit_style)
            ax.set_aspect("equal", adjustable="box")
            ax.set(xlabel=r"$x$ [$R_\odot$]", ylabel=r"$y$ [$R_\odot$]")
        if plots == {"orbit"} and not snr_table:
            continue
        if len(time) < 2:
            raise ValueError(f"{path}: orbit is too short for waveform sampling at {dt:g} s")
        t, plus, cross, f, hp, hx = h(*orbit, meta["m1"], meta["m2"], distance, phi, theta, dt=dt, convention=convention, taper_cycles=taper_cycles)
        snrs.append(SNR(f, hp, hx, distance))
        if snr_table:
            rows.append(dict(case=case.name, profile=meta["profile"], solver=meta["solver"],
                             profile_grid=meta.get("profile_grid", "unrecorded"),
                             sound_speed=meta.get("sound_speed", "unrecorded"),
                             termination=meta.get("termination", "unrecorded"),
                             separation_Rsun=radius[-1], distance_kpc=distance,
                             inclination_rad=theta, azimuth_rad=phi, cadence_s=dt,
                             fft=convention, taper_cycles=(3 if taper_cycles is None else taper_cycles)
                             if convention == "physical" else "",
                             low_Hz=SNR_BAND[0], high_Hz=SNR_BAND[1], snr=snrs[-1]))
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
            hc = characteristic_strain(f, hp, hx)
            chirp = masses[-1]
            sensitivity_style = dict(style, label=rf"{label}, $\mathcal{{M}}={chirp:.2f}\,M_\odot$")
            if case.name in {"rg1-tides", "rg3-tides", "rg5-tides", "rg10-tides"}:
                sensitivity_style["label"] = (rf"$M_{{\rm RG,init}}={case.model[2:]}\,M_\odot$, "
                                              rf"$\mathcal{{M}}={chirp:.2f}\,M_\odot$")
            _plot_spectrum(fig_axes["sensitivity"][1], f, hc, sensitivity_style)
        del t, plus, cross, f, hp, hx
    if "sensitivity" in plots:
        f_noise, hn = noise_curve(*(frequency_range or (1e-5, 1.0)))
        ax = fig_axes["sensitivity"][1]
        ax.loglog(f_noise, hn, "--", color="black", linewidth=1.4, label="LISA sensitivity")
        ax.set(xlabel=r"Frequency [$\mathrm{Hz}$]", ylabel="Characteristic strain")
        if frequency_range:
            ax.set_xlim(*frequency_range)
        ax.grid(False, which="both")
    if "snr-grid" in plots:
        if len(np.unique(masses)) < 2:
            raise ValueError("An SNR grid needs at least two distinct chirp masses.")
        order = np.argsort(masses)
        fig, _ = snr_grids(np.asarray(masses)[order], np.asarray(snrs)[order], d0=distance)
        save(fig, directory, "snr-grid")
    for name, (fig, ax) in fig_axes.items():
        if name == "sensitivity":
            fig.legend(*ax.get_legend_handles_labels(), loc="upper left",
                       bbox_to_anchor=(0.99, 0.96), frameon=False, handlelength=1, fontsize=12)
        elif name != "orbit" or len(paths) > 1:
            ax.legend(frameon=False, handlelength=1.4)
        save(fig, directory, name)
    if rows:
        with (directory / "snr.csv").open("w", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=rows[0])
            writer.writeheader()
            writer.writerows(rows)
