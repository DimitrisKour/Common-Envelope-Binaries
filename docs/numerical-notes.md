# Numerical notes

The reference for this refactor is [the original source at d929c3f](https://github.com/DimitrisKour/Common-Envelope-Binaries/tree/d929c3fc72fd6fea7e2950e30a5581db9cfb9750). The named cases follow the assignments and calls in that revision.

## Choices to revisit in a physics change

- **Giant with profile 85.** The non-tidal driver assigns a 0.6 M☉ companion. The tidal driver assigns 1.0 M☉ under a 0.6 M☉ heading. The catalogue records both executed masses. A controlled comparison requires choosing the same companion mass explicitly.
- **Betelgeuse examples.** Both old drivers labelled 15 and 20 M☉ select the 1 M☉ giant's profile 20 and history row 799. Both use a 1.5 M☉ companion of radius 2 R☉. For this profile the initial separation is about 5.965 R☉, already within the stopping radius of about 12.030 R☉. The preset `betelgeuse-thesis` reproduces this single-sample setup. It requires independently chosen stellar profiles and initial conditions before interpreting it as an RSG inspiral.
- **Giant drag cutoffs.** The standard giant runs include the helium-core radius in the minimum impact parameter. Supplementary non-tidal giant runs pass the non-giant branch of a different force function and use the focusing radius alone. Supplementary tidal giant runs and the light tidal giant runs use the companion-radius floor. The force cutoff and the integration stopping radius are recorded independently.
- **Step selection.** RKF and Dormand–Prince both use three radius zones. At exactly the outer threshold, the historical strict inequalities select the innermost step. The Python inner step is usually 1e-6 day. The Cython routines use 1e-5 day there. Neither implementation estimates local error to choose a step. The thesis mode discards the crossing step. The new event mode localizes it.
- **Sonic boundary.** The original tidal force has no finite branch at exactly Mach 1. The tidal runner reports that condition explicitly. Choosing a transition prescription is a separate modelling decision.
- **Waveform sampling.** The default transform includes both endpoints on a uniform grid with spacing no larger than the requested cadence. It uses that grid's actual spacing in seconds for the FFT frequency bins and amplitudes. The optional `--fft-convention thesis` reproduces the original grid, normalization and window order.
- **Euler–Heun helper.** This historical helper advances the state using two derivative evaluations at the same time and records a time advance of twice the supplied step. Its name and update warrant a separate numerical review. The thesis RKF and Dormand–Prince runners do not use it.

## Reproducibility

The regression comparison used the 1 M☉ profile and the original source at the revision above. The main-sequence cases were integrated to their stopping condition. The initial equivalence check for the giants covered two days. Each comparison covered both Python solvers, with and without tides, and checked all five trajectory arrays, both time-domain polarizations and the historical Fourier outputs. The original source and the refactored code were run in the same Python environment.

The archived pickles are separate historical products. The LFS pointer for the original non-tidal main-sequence DP archive records 145,221 bytes. A new serialization of the current source run has a different size. Establishing agreement with those historical trajectories requires loading the LFS payloads and comparing their arrays. The figures in the README use newly integrated trajectories.


## Fourier comparison

For the default transform, the magnitude of the continuous Fourier transform of each polarization is approximated by `dt_seconds * abs(rfft(h * window, n=fft_size))`. The default Tukey window spans the physical record and tapers its edges. The controlled comparison below used a Blackman–Harris window. Extra zeros refine the frequency grid. A shorter sampling interval extends the Nyquist frequency. The amplitude describes the tapered signal, with no sinusoidal coherent-gain correction. The historical transform instead applied the first half of a window twice the record length and used `86400 / sqrt(fft_size)` as its amplitude scale when the padding factor was two.

The table isolates these effects on the **same 1 M☉ giant trajectory and original 5-second grid**, holding the source distance, inclination, detector response and noise curve fixed. Entries give the **maximum pointwise ratio** of characteristic strain to the plotted LISA noise curve between 10⁻⁵ and 0.1 Hz. All four maxima occur near 3.16 mHz. The ratio is distinct from an integrated matched-filter SNR.

| Blackman–Harris window | Thesis amplitude scale | Continuous-transform amplitude scale |
| --- | ---: | ---: |
| Window spans signal plus zeros | 9.56 | 0.690 |
| Window spans physical signal | 5.89 × 10⁻⁴ | 4.25 × 10⁻⁵ |

With padding by a factor of two, the old window attained nearly its maximum at the last physical sample, followed by a jump to zero. The full-record window tapers the terminal plunge strongly. Recovering a physical detectability estimate for an inspiral with an abrupt model endpoint requires assessing how the waveform should end and how sensitive the answer is to the taper. The corrected FFT alone addresses the transform of the specified finite signal. The detector response and tabulated noise conversion in the plotted comparison follow the original thesis convention.

The earlier 2-second Blackman–Harris run gave a peak ratio of 4.25 × 10⁻⁵ for this system. The FFT uses all samples. For long spectra the renderer retains local minima and maxima in logarithmic frequency bins to keep the PDF tractable.

## Window and SNR audit

The 1 M☉ giant spends about 45 days in the integration and only 45 minutes above a quadrupole frequency of 3 mHz, estimated from the orbital angular velocity divided by π. At the endpoint its GW period is 125 s. A full-record Blackman–Harris window gives this final interval almost zero weight. A blanket correction for window gain cannot restore the spectrum of a strongly evolving inspiral.

For this audit all four saved DP trajectories use the README orientation and distance (edge-on, 7 kpc). The integration band is 10⁻⁵–0.1 Hz and the cadence is 5 s. The table gives **integrated amplitude SNR**. The first pair of columns keeps the original thesis detector weighting fixed. The last three use a one-sided effective LISA strain PSD, including the four-year Galactic confusion fit, with the response included in the denominator once. Four years parameterizes the foreground fit only. The signal duration is the duration of each simulated inspiral.

| Initial giant mass (M☉) | Thesis noise, full BH | Thesis noise, 3 cycles | Effective PSD, 1 cycle | Effective PSD, 3 cycles | Effective PSD, 10 cycles |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 1.51e-5 | 0.242 | 0.621 | 0.618 | 0.576 |
| 3 | 1.05e-5 | 0.154 | 0.422 | 0.385 | 0.202 |
| 5 | 9.30e-6 | 0.133 | 0.317 | 0.306 | 0.181 |
| 10 | 7.05e-6 | 0.0747 | 0.196 | 0.134 | 0.0374 |

To reproduce the short tapers, use a symmetric Tukey window on the physical samples with `alpha = 2 * cycles * terminal_gw_period / record_duration`, where both durations have the same units. This gives each edge the stated number of terminal-period equivalents. Use the actual timestep in seconds times the FFT, with zero padding after windowing. The effective PSD is the Robson–Cornish–Liu instrument power from Eq. (12) divided by the approximate response from Eq. (9), plus Eq. (14) with the four-year parameters in Table 1. Integrate four times the sum of the two polarization powers divided by this effective PSD over positive frequencies. At 2 s the 1 M☉ three-cycle result is 0.61806, compared with 0.61802 at 5 s. These taper lengths probe sensitivity to the unmodeled endpoint. The 10 M☉ case has appreciable dependence on that choice. [LISA sensitivity and response conventions](https://arxiv.org/abs/1803.01944)

**Normalization checks.** Time-domain strain is dimensionless, each Fourier amplitude has units of seconds, the one-sided strain PSD has units of seconds and the integrated SNR is dimensionless. A rectangularly windowed bin-centred cosine of amplitude A returns A N Δt/2 in its positive-frequency bin. Parseval's identity agrees to within 5e-16 relative error for both the rectangular and Blackman–Harris windows at 1×, 2× and 4× padding. An independent circular-quadrupole calculation in SI agrees with the code to about 0.3% using the repository's rounded stellar-unit constants. For the actual 1 M☉ giant, a separate Cartesian projection using accelerations evaluated from the orbit equations was compared with the interpolated, finite-difference implementation at sampled times including the final plunge (2 s cadence, observer azimuth 0.28 and inclination 0.7 radians). Relative rms residuals are 0.057% in plus and 0.017% in cross. These checks cover normalization and extraction within the specified point-mass quadrupole model.

**Detector inconsistency in the thesis convention.** The earlier README plot used the square root of frequency times half the tabulated PSD for its noise amplitude. The historical SNR integrator used the full table. With the historical characteristic strain, integrating the plotted squared signal-to-noise ratio over log frequency gives twice the reported squared SNR in the same band. The historical SNR routine also extrapolated the table below 10⁻⁵ Hz. The audit restricts both integrations to a common tabulated band. The file has no header identifying its response, channel, foreground or sidedness conventions. The current defaults and the effective-PSD columns use the independently specified model above.

Ginat et al. use a Tukey window and report compact-envelope LISA SNRs of 4.6, 0.42 and 0.57 for a 0.6 M☉ white dwarf with 5, 8 and 15 M☉ donors at 10 kpc. Their giants were evolved to 110 solar radii and their modeled evolution includes a terminal high-amplitude burst. The thesis giant runs stop at the core radius plus six companion radii. A direct reproduction requires matching the profiles, stopping condition, source orientation and detector convention. [Ginat et al., Sections 3–4 and Table 1](https://doi.org/10.1093/mnras/staa465)

## LISA noise curve check

Both the plot and the integral now use the effective one-sided strain PSD from Eqs. (13) and (14) of Robson, Cornish & Liu, with the four-year confusion foreground. The source characteristic strain is `2 f sqrt(|hp|² + |hx|²)`. The characteristic noise is `sqrt(f Sn)`. Integrating the squared ratio over log frequency gives the same squared SNR as integrating `4 (|hp|² + |hx|²) / Sn` over frequency. The default SNR integrates the available FFT bins from 10⁻⁵ to 0.1 Hz. The figure's frequency limits only change the display. Each Tukey edge spans three terminal GW periods by default, capped at half the record for short trajectories.

I compared the columns of the original headerless noise file with the published sensitivity in the same units. Across the plotted band, 10⁻⁵–0.2 Hz, **half the archived PSD agrees within 0.5% with the instrument term in the simplified Eq. (1)** and within 1.8% with the instrument term in Eq. (13). This supports dividing that particular table by two for the two-channel instrument sensitivity. Numerical agreement alone cannot establish the file's original channel or sidedness convention. The new analytic PSD already includes the two-channel response. Applying another factor of one half to it would lower the characteristic noise by a factor of √2.

| Frequency (mHz) | Historical table, sqrt(f S_table / 2) | New analytic curve, sqrt(f Sn) | Published numerical response + foreground |
| ---: | ---: | ---: | ---: |
| 0.1 | 4.597e-19 | 4.628e-19 | 4.628e-19 |
| 1 | 4.045e-21 | 9.109e-21 | 9.108e-21 |
| 3 | 9.582e-22 | 9.684e-22 | 9.653e-22 |
| 10 | 1.204e-21 | 1.201e-21 | 1.166e-21 |
| 100 | 1.469e-20 | 1.459e-20 | 1.269e-20 |
| 200 | 4.066e-20 | 4.037e-20 | 3.582e-20 |

The reference column combines the authors' tabulated single-channel response multiplied by two, their Michelson instrument power and the four-year Galactic foreground. The analytic and tabulated-response characteristic noise amplitudes agree within 3.1% from 10⁻⁵ to 0.01 Hz. At higher frequencies the analytic approximation smooths structure in the numerical response. The historical table follows the instrument curve through the millihertz foreground feature. [Published model](https://arxiv.org/abs/1803.01944) · [Authors' numerical response and code](https://github.com/eXtremeGravityInstitute/LISA_Sensitivity)

## Stellar profiles and stopping separations

The profile check covers all eleven selected snapshots across the five MESA datasets. Each filename maps to its header model through `profiles.index`. All eleven original zero-based history offsets were correct. The loader now resolves the history by model number, checks the latest matching row against the snapshot age, stellar mass and helium-core mass, and checks the outer mesh radius and enclosed mass. It records the resolved row and model with the trajectory. [MESA output documentation](https://docs.mesastar.org/en/stable/using_mesa/output.html)

The original reader reversed the surface-first rows consistently, converted `logT` using base ten to kelvin, converted `logRho` from log₁₀(g cm⁻³) and treated total pressure as a linear quantity in dyn cm⁻². The interpolation assigned all variables to the outer faces. Enclosed mass belongs on the faces, while temperature, density and pressure describe cells. The corrected grid places the cell values at arithmetic radial midpoints reconstructed from adjacent faces. These full-star profiles extend to the center. The interpolator holds the first and last cell values to their bounding faces, and disables extrapolation outside the stellar mesh. The historical face assignment remains selectable. The rerun interpolates the adiabatic sound speed computed in each cell as `sqrt(gamma1 * pressure / density)`; the thesis ideal gas uses `sqrt((5/3) k_B T / m_p)`. [MESA cell and face quantities, Fig. 9](https://doi.org/10.1088/0067-0049/192/1/3)

| Tidal donor | Model | Inner-zone T (K) | Outer-zone T (K) | Thesis cutoff (R☉) | First Roche limit (R☉) | Contact (R☉) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 M☉ | 800 | 3.3285e7 | 4555.6 | 0.10833 | 0.11708 | 0.04333 |
| 3 M☉ | 7650 | 1.2412e8 | 5056.8 | 0.13877 | 0.19632 | 0.07377 |
| 5 M☉ | 3507 | 1.2187e8 | 4413.7 | 0.16359 | 0.25691 | 0.09859 |
| 10 M☉ | 1375 | 1.4377e8 | 4011.5 | 0.24312 | 0.40613 | 0.17812 |

For these four files, density times shell volume independently reproduces each enclosed-mass increment within 0.10% using nominal solar units. At the proposed Roche limits, the ratios of adiabatic MESA to thesis sound speed are 1.19, 1.27, 1.05 and 1.13 in ascending donor mass.

**Which separation to use.** For a giant with a resolved helium core, use the outermost of three limits: core Roche filling, companion Roche filling, and geometric contact. The two Roche estimates use the MESA helium-core radius and mass, the companion mass and its specified radius (the thesis WD relation gives 0.013 R☉ at 1 M☉), and Eggleton's volume-equivalent lobe radius. At these four boundaries the core fills first. Contact alone gives a useful later endpoint for comparison. An inner mesh guard also keeps the companion within the resolved radial domain on approach to the center. For coreless main-sequence profiles the automatic limit is the companion's inner edge reaching the innermost resolved face. It is a numerical validity limit. [Eggleton (1983)](https://doi.org/10.1086/160960)

The core Roche condition approximates the embedded core and companion as a circular, synchronous two-body system. The enclosed mass at the four Roche limits exceeds the assigned core mass by roughly 4–11%. Envelope deformation, mass transfer, disruption and envelope ejection are outside the static spherical model. Consequently the result is the SNR accumulated up to the stated validity limit. Establishing a post-CE separation or a full merger SNR requires additional evolution. [Common-envelope review](https://doi.org/10.1007/s00159-013-0059-2)

The Python and compiled DP/RKF backends bracket an inward crossing and use cubic Hermite interpolation of the step to include the event time and all four terminal state components. Time-limited runs are labeled separately. The cluster pipeline requires a localized endpoint and writes the four source SNRs using the existing one-sided PSD, 2 s waveform cadence and three-cycle taper. The existing README figure and SNRs are the prior thesis-cutoff comparison.
