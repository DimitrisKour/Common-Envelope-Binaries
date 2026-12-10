# Numerical notes

The reference for this refactor is [the original source at d929c3f](https://github.com/DimitrisKour/Common-Envelope-Binaries/tree/d929c3fc72fd6fea7e2950e30a5581db9cfb9750). The named cases follow the assignments and calls in that revision.

## Choices to revisit in a physics change

- **Giant with profile 85.** The non-tidal driver assigns a 0.6 M☉ companion. The tidal driver assigns 1.0 M☉ under a 0.6 M☉ heading. The catalogue records both executed masses. A controlled comparison requires choosing the same companion mass explicitly.
- **Betelgeuse examples.** Both old drivers labelled 15 and 20 M☉ select the 1 M☉ giant's profile 20 and history row 799. Both use a 1.5 M☉ companion of radius 2 R☉. For this profile the initial separation is about 5.965 R☉, already within the stopping radius of about 12.030 R☉. The preset `betelgeuse-thesis` reproduces this single-sample setup. It requires independently chosen stellar profiles and initial conditions before interpreting it as an RSG inspiral.
- **Giant drag cutoffs.** The standard giant runs include the helium-core radius in the minimum impact parameter. Supplementary non-tidal giant runs pass the non-giant branch of a different force function and use the focusing radius alone. Supplementary tidal giant runs and the light tidal giant runs use the companion-radius floor. The force cutoff and the integration stopping radius are recorded independently.
- **Step selection.** RKF and Dormand–Prince both use three radius zones. At exactly the outer threshold, the historical strict inequalities select the innermost step. The Python inner step is usually 1e-6 day. The Cython routines use 1e-5 day there. Neither implementation estimates local error to choose a step. Both discard the first sample that crosses the stopping radius.
- **Sonic boundary.** The original tidal force has no finite branch at exactly Mach 1. The tidal runner reports that condition explicitly. Choosing a transition prescription is a separate modelling decision.
- **Waveform sampling.** The default transform includes both endpoints on a uniform grid with spacing no larger than the requested cadence. It uses that grid's actual spacing in seconds for the FFT frequency bins and amplitudes. The optional `--fft-convention thesis` reproduces the original grid, normalization and window order.
- **Euler–Heun helper.** This historical helper advances the state using two derivative evaluations at the same time and records a time advance of twice the supplied step. Its name and update warrant a separate numerical review. The thesis RKF and Dormand–Prince runners do not use it.

## Reproducibility

The regression comparison used the 1 M☉ profile and the original source at the revision above. The main-sequence cases were integrated to their stopping condition. The initial equivalence check for the giants covered two days. Each comparison covered both Python solvers, with and without tides, and checked all five trajectory arrays, both time-domain polarizations and the historical Fourier outputs. The original source and the refactored code were run in the same Python environment.

The archived pickles are separate historical products. The LFS pointer for the original non-tidal main-sequence DP archive records 145,221 bytes. A new serialization of the current source run has a different size. Establishing agreement with those historical trajectories requires loading the LFS payloads and comparing their arrays. The figures in the README use newly integrated trajectories.


## Fourier comparison

For the default transform, the magnitude of the continuous Fourier transform of each polarization is approximated by `dt_seconds * abs(rfft(h * window, n=fft_size))`. The Blackman–Harris window spans the physical record. Extra zeros refine the frequency grid. A shorter sampling interval extends the Nyquist frequency. The amplitude describes the tapered signal, with no sinusoidal coherent-gain correction. The historical transform instead applied the first half of a window twice the record length and used `86400 / sqrt(fft_size)` as its amplitude scale when the padding factor was two.

The table isolates these effects on the **same 1 M☉ giant trajectory and original 5-second grid**, holding the source distance, inclination, detector response and noise curve fixed. Entries give the **maximum pointwise ratio** of characteristic strain to the plotted LISA noise curve between 10⁻⁵ and 0.1 Hz. All four maxima occur near 3.16 mHz. The ratio is distinct from an integrated matched-filter SNR.

| Blackman–Harris window | Thesis amplitude scale | Continuous-transform amplitude scale |
| --- | ---: | ---: |
| Window spans signal plus zeros | 9.56 | 0.690 |
| Window spans physical signal | 5.89 × 10⁻⁴ | 4.25 × 10⁻⁵ |

With padding by a factor of two, the old window attained nearly its maximum at the last physical sample, followed by a jump to zero. The full-record window tapers the terminal plunge strongly. Recovering a physical detectability estimate for an inspiral with an abrupt model endpoint requires assessing how the waveform should end and how sensitive the answer is to the taper. The corrected FFT alone addresses the transform of the specified finite signal. The detector response and tabulated noise conversion in the plotted comparison follow the original thesis convention.

The 2-second README run gives a peak ratio of 4.25 × 10⁻⁵ for this system. The FFT uses all samples. For long spectra the renderer retains local minima and maxima in logarithmic frequency bins to keep the PDF tractable.
