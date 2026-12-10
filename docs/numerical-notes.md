# Numerical notes

The reference for this refactor is [the original source at d929c3f](https://github.com/DimitrisKour/Common-Envelope-Binaries/tree/d929c3fc72fd6fea7e2950e30a5581db9cfb9750). The named cases follow the assignments and calls in that revision.

## Choices to revisit in a physics change

- **Giant with profile 85.** The non-tidal driver assigns a 0.6 M☉ companion. The tidal driver assigns 1.0 M☉ under a 0.6 M☉ heading. The catalogue records both executed masses. A controlled comparison requires choosing the same companion mass explicitly.
- **Betelgeuse examples.** Both old drivers labelled 15 and 20 M☉ select the 1 M☉ giant's profile 20 and history row 799. Both use a 1.5 M☉ companion of radius 2 R☉. For this profile the initial separation is about 5.965 R☉, already within the stopping radius of about 12.030 R☉. The preset `betelgeuse-thesis` reproduces this single-sample setup. It requires independently chosen stellar profiles and initial conditions before interpreting it as an RSG inspiral.
- **Giant drag cutoffs.** The standard giant runs include the helium-core radius in the minimum impact parameter. Supplementary non-tidal giant runs pass the non-giant branch of a different force function and use the focusing radius alone. Supplementary tidal giant runs and the light tidal giant runs use the companion-radius floor. The force cutoff and the integration stopping radius are recorded independently.
- **Step selection.** RKF and Dormand–Prince both use three radius zones. At exactly the outer threshold, the historical strict inequalities select the innermost step. The Python inner step is usually 1e-6 day. The Cython routines use 1e-5 day there. Neither implementation estimates local error to choose a step. Both discard the first sample that crosses the stopping radius.
- **Sonic boundary.** The original tidal force has no finite branch at exactly Mach 1. The tidal runner reports that condition explicitly. Choosing a transition prescription is a separate modelling decision.
- **Waveform sampling.** The original waveform code uses an endpoint-inclusive time grid with `int(t_end / dt)` points, then passes the requested `dt` to the FFT. The actual grid spacing therefore differs slightly. The FFT normalization, window placement and LISA response follow the original implementation. The README figures use these conventions.
- **Euler–Heun helper.** This historical helper advances the state using two derivative evaluations at the same time and records a time advance of twice the supplied step. Its name and update warrant a separate numerical review. The thesis RKF and Dormand–Prince runners do not use it.

## Reproducibility

The regression comparison used the 1 M☉ profile and the original source at the revision above. The main-sequence cases were integrated to their stopping condition. The giant cases were checked for two days. Each comparison covered both Python solvers, with and without tides, and checked all five trajectory arrays, both time-domain polarizations and the Fourier outputs. The original source and the refactored code were run in the same Python environment.

The archived pickles are separate historical products. The LFS pointer for the original non-tidal main-sequence DP archive records 145,221 bytes. A new serialization of the current source run has a different size. Establishing agreement with those historical trajectories requires loading the LFS payloads and comparing their arrays. The figures in the README use newly integrated trajectories.
