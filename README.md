# Gravitational waves from common-envelope binary inspirals

Computational companion to the physics thesis *Gravitational Wave Emission from Binary Common Envelope Inspirals*. The code integrates a compact companion's orbit through a MESA stellar profile under gas dynamical friction, with optional tidal interactions. A saved trajectory supplies the quadrupole waveforms and the comparison with LISA sensitivity.

### Relative orbit

![Dormand–Prince relative orbit of a white dwarf in a main-sequence envelope, in solar radii](results/readme/orbit.png)

A 1 M☉ white dwarf spirals into the 1 M☉ main-sequence model (MESA model 300, profile 9). The black line shows the non-tidal Dormand–Prince solution in the orbital plane.

### Four tidal giant inspirals

![Characteristic strain for four tidal giant inspirals and the two-channel LISA sensitivity curve](results/readme/sensitivity.png)

Each tidal inspiral uses a 1 M☉ white dwarf at 7 kpc, viewed edge-on. The displayed trajectories use the thesis stopping prescription, original thermodynamic grid and ideal-gas sound speed. Updated endpoint and MESA-EOS runs are prepared below. The Dormand–Prince trajectories are sampled every 2 seconds. A symmetric Tukey window tapers each edge over three terminal GW periods before zero-padding. The panel shows characteristic strain through 0.2 Hz. The LISA curve uses the one-sided, sky-averaged two-channel effective strain PSD, including the four-year Galactic foreground fit. The same PSD enters the plotted noise and the SNR integral. [Robson, Cornish & Liu (2019)](https://arxiv.org/abs/1803.01944)

| Initial giant mass (M☉) | Integrated SNR, 10⁻⁵–0.1 Hz |
| ---: | ---: |
| 1 | 0.618 |
| 3 | 0.385 |
| 5 | 0.306 |
| 10 | 0.134 |

Use `--taper-cycles 1` or `--taper-cycles 10` to test how strongly the modeled endpoint affects these values. The [window and SNR audit](docs/numerical-notes.md#window-and-snr-audit) gives the comparison. The [noise-curve check](docs/numerical-notes.md#lisa-noise-curve-check) compares the historical noise table and the published sensitivity. Both figures are also available as [orbit PDF](results/readme/orbit.pdf) and [sensitivity PDF](results/readme/sensitivity.pdf).

## Reproduce the figures

Run from the root of a checkout with Python 3.10 or later. On a cluster, run the integrations in a compute allocation. The plotting command works without a display.

```bash
python -m venv .venv
source .venv/bin/activate
python -m pip install -e .

python examples/run_inspiral.py --case ms1 --stop-rule thesis --profile-grid thesis --sound-speed thesis
python examples/analyze_orbit.py runs/ms1-dp-python.npz \
    --plots orbit --output runs/figures

for mass in 1 3 5 10; do
    python examples/run_inspiral.py --case "rg${mass}-tides" --stop-rule thesis --profile-grid thesis --sound-speed thesis
done
python examples/analyze_orbit.py \
    runs/rg1-tides-dp-python.npz runs/rg3-tides-dp-python.npz \
    runs/rg5-tides-dp-python.npz runs/rg10-tides-dp-python.npz \
    --plots sensitivity --distance 7 --dt 2 --frequency-range 1e-5 0.2 --output runs/figures
```

The analysis writes PNG and PDF versions to the selected directory. Each new orbit carries its masses, profile, history index, original case settings, solver and backend. Orbit time is in days, separation in solar radii and phase in radians. The stored angular velocity is in radians per day. Use an explicit `--output` filename when varying a preset so you can keep both runs.

## Rerun the four giants on a cluster

From the checkout, activate the Python environment and run the profile check once. The batch runs use cell-centered MESA thermodynamics, adiabatic sound speed and the first core/companion Roche-lobe or contact event. The figure job reads all four completed trajectories and writes `snr.csv` plus the PNG and PDF in `runs/giant-endpoints/roche-mesa-mesa/`. Each output row identifies the stellar profile, sound speed, terminal event and final separation. [Endpoint and profile audit](docs/numerical-notes.md#stellar-profiles-and-stopping-separations)

```bash
python examples/check_profiles.py
orbit_job=$(sbatch --parsable --array=0-3 --time=06:00:00 --mem=4G examples/giant_batch.sh orbit)
sbatch --dependency=afterok:"${orbit_job%%;*}" --time=01:00:00 --mem=8G examples/giant_batch.sh figures
```

Supply the cluster's account or partition flags if required. Outside Slurm, run `bash examples/giant_batch.sh orbit INDEX` for indices 0 through 3, then `bash examples/giant_batch.sh figures`. To quantify endpoint dependence, repeat both stages with `export STOP_RULE=contact`. To isolate the sound-speed assumption, use `SOUND_SPEED=thesis` with the same endpoint and mesh. Each combination writes a separate directory. The general orbit CLI retains the thesis sound-speed default for controlled comparisons. The cluster script explicitly selects `mesa`.

## Choose a calculation

| Task | Example |
| --- | --- |
| See the available cases and options | `python examples/run_inspiral.py --help` |
| Integrate a giant with the Fehlberg solver | `python examples/run_inspiral.py --case rg1 --solver rkf` |
| Run a short tidal calculation | `python examples/run_inspiral.py --case rg1-tides --max-days 2 --output runs/rg1-tides-2d.npz` |
| Analyze a thesis archive | `python examples/analyze_orbit.py "results/04a-Results/04a - 02.pkl" --plots waveform spectrum sensitivity` |
| Compare the original integrators | `python examples/analyze_orbit.py "results/04a-Results/04a - 01.pkl" "results/04a-Results/04a - 02.pkl" --plots diagnostics` |
| Make a chirp-mass versus distance SNR grid | `python examples/analyze_orbit.py "results/04a-Results/04a - 02.pkl" "results/04a-Results/04a - 06.pkl" "results/04a-Results/04a - 08.pkl" "results/04a-Results/04a - 10.pkl" --plots snr-grid` |
| Compare the circular-orbit drag diagnostic in MS and giant stars | `python examples/compare_drag.py --mass 1` |
| Reproduce the Roche-overflow example | `python examples/roche_overflow.py` |

The [case catalogue](src/common_envelope/cases.csv) contains the parameters used by the original drivers. Names beginning with `ms` and `rg` select main-sequence and giant models. The `-tides` suffix selects a tidal calculation. The `light-` and `extra-` families reproduce the light-companion and supplementary experiments. The two 5 M☉ giant profiles have separate presets, `rg5` and `rg5-p85`. The [profile catalogue](src/common_envelope/profiles.csv) pairs each filename with its zero-based history row. The [archive map](src/common_envelope/archives.csv) also includes the old paths for experiments whose outputs were stored outside Git.

## Repository layout

| Path | Contents |
| --- | --- |
| [src/common_envelope/](src/common_envelope/) | Orbit equations, integrators, stellar structure, waveforms, diagnostics, I/O and case catalogues |
| [data/mesa/](data/mesa/) | Five original MESA-Web datasets with profiles and histories |
| [data/lisasens.txt](data/lisasens.txt) | Archived thesis LISA noise table |
| [examples/](examples/) | Runnable analyses and [original notebooks](examples/notebooks/), including the Roche potential and symbolic quadrupole derivation |
| [results/](results/) | The four archived simulation tasks (04a/04b without tides, 06a/06b with tides), archived SNR grids, critical-separation plots and the README figures |
| `runs/` | Local output from new integrations and figures |

Use `git lfs pull` in the checkout to download archived pickle payloads. The packaged MESA and LISA inputs are ordinary Git files. An editable installation resolves them from the checkout, or you can set `CE_DATA_DIR` to the absolute path of a separate data directory. Some original notebook and figure styles use LaTeX.

## Numerical methods

Both Python solvers use fifth-order updates with the original radius-dependent step sizes and stopping rule. The optional Cython implementations retain their own historical inner step. To build them in the checkout with a C compiler and Python development headers:

```bash
python -m pip install -e '.[cython]'
python setup.py build_ext --inplace
python examples/run_inspiral.py --case ms1 --backend cython
```

Run `python -m unittest discover -s tests` for step selection, stopping and Fourier-transform regressions. The [numerical notes](docs/numerical-notes.md) record the source-level differences between model families, the Betelgeuse setup and the validation scope.
