# Can one observer predict another observer’s position and velocity records?

Yes on a **commissioned quantum detector bench**. We fit a tagged source using only observer A's localization records at three early epochs and calibrate observer B on separate lamps and velocity standards. The fitted model predicts held B's late position and velocity means for two mirror preparations without opening either B's target records or the generator's source location and mean velocity. A's early localization also changes the width of B's later position distribution. Realizing these rulers, clocks and instruments from native v3 records remains a separate problem. [Detector summaries and example joined trials](observer-motion-suite.json) · [Executable](observer_motion_suite.py)

## What gets measured

One target is issued per trial. A and B acquire their own detector records with an agreed trial identifier. We supply a three-axis laboratory, free-particle Hamiltonian \(H=P^2/(2M)\) with calibrated \(M=2.5\) and \(\hbar=1\), affine readout clocks, and a drifting and rotated B frame. The affine clock readout is an electronics calibration, not relativistic time dilation. The laboratory geometry is supplied, not inferred from port labels. Neither the value of \(M\) nor the existence of the target on an unobserved path is inferred by the experiment.

Six separately booked lamps calibrate B's three position axes, origin, drift and affine clock transform. Two further lamp acquisitions are held out as checks. Three distinct reference velocities calibrate B's spectrometer. The forecaster then gets A's position records at times \(0,0.85,1.70\), the calibrated instrument parameters, and the intended times of the late measurements. It fits a common mean \(a+vt\) and diagonal spreads \(\Sigma_x+t^2\Sigma_v\) from the position summaries, removing calibrated detector noise. The declared Gaussian preparation has zero initial position–velocity covariance. None of B's target results is used in the fit.

The held banks contain the following outcomes on independent cohorts with the same preparation.

- A records a finite-resolution position at time \(2.4\). At B's held clock reading \(3.90355\), the corresponding late position is registered. Each joint trial ties these **records**, not a simulated trajectory, to the same preparation.
- On a separate cohort with the same early A instrument, B records a momentum-spectrum-derived velocity at that same held epoch. Its decoder is held fixed from the velocity standards. It is not the difference between two B position readings.
- In a late-only control, B records position with no early A instrument, not merely with its result hidden.

## State update and independent propagation check

For each component, the finite-resolution A pointer for outcome \(z\) multiplies a wavefunction by
\[
M_z(x)=(2\pi s_A^2)^{-1/4}\exp[-(x-z)^2/(4s_A^2)].
\]
Its outcome uncertainty is \(s_A\). The nonselective channel adds \(\hbar^2/(4M^2s_A^2)\) velocity variance without changing the mean. Accordingly the predicted late position variance rises by \((t_B-t_A)^2\hbar^2/(4M^2s_A^2)\) per surveyed axis. A conditioned prediction of B also depends on the particular A outcome. We compute this with the Gaussian conditional expectation of the registered effects, not by assigning an undisturbed path between them. The positive Gaussian phase-space integrals in the executor evaluate these particular quantum instruments. They are not latent position records. A separate 16,384-point complex Fourier propagation checks the position update and later variance at a fixed pointer outcome to \(10^{-10}\).

## Held results

Each bank contains 131,072 fresh simulated trials. Errors in the first two columns are Euclidean errors of the held B means in calibrated bench units.

| Preparation | Held position mean error | Held velocity mean error | Increase in late position variance per axis with the early probe |
|---|---:|---:|---:|
| Above A's plane | 0.0082 | 0.0029 | 1.2213 |
| Below A's plane | 0.0129 | 0.0043 | 1.2194 |

The finite-meter prediction for the increase is 1.2102 in either preparation. The per-trial conditional prediction uses A's actual pointer result. Across the six cumulative one-standard-deviation comparisons, **68.05–68.44%** of residuals fell inside, versus a Gaussian prediction of **68.27%**. Only **34.77–36.14%** fell inside the narrower intervals of the otherwise matched, no-backaction model. Position means can transfer while a no-disturbance model for position outcomes fails.

There is a second check with a different detector. On the above-plane preparation, select the upper versus lower half of A's recorded normal positions. B's separate normal velocity meter gives about **0.450 versus −0.084**, compared with the conditional predictions **0.448 versus −0.080**. Both groups contain more than 65,000 trials. This is a conditioned record comparison. It is not an unconditional acceleration induced by looking at the particle.

The two preparations are exactly indistinguishable by A's first two position components, which have identical distributions at every epoch. Their held mean normal components at B are **0.997 and −2.062** in the independently surveyed orientation. It is B's normal detector, and A's calibration of its own third axis when making a full prediction, that add information beyond the plane. On the native route-only geometry a flat and a folded chart instead remain indistinguishable in the existing readout. [Separate native-fixture fold control](HELD_VIEW_MOTION.md)

This positive control supplies an acquisition pattern for OPH. Calibrate clocks and directions with known comparisons, predict a fourth reading from the disclosed records, and test the conditional statistics with and without the first detector. It does not create a native third direction, an observer proper clock, or an intrinsic mass from the guide.

From the RER checkout:

~~~sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B \
  -m model.candidate_laws.reciprocal_seam.particles.standard_model.observer_motion_suite --verify
~~~
