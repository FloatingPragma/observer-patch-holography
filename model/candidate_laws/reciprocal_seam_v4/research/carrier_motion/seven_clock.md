# Dating the seven stops from the terminal field readings

**2a · The local experiment.** P and Q can each order all seven unmonitored stops using one threshold on one terminal field reading. Each can also estimate a modular phase with a calibrated score. The score uses the signed exchange law on a specified finite orbit. Reversing every complex phase gives identical placement counts.

**2b · Common dates.** Both teams identify the same order from separately relabelled copies. On the cycle average of the sharp X launch, exactly one pair of modes has positive modular phase below π for the registered return in decreasing weight order. Its duration is **3.82037793 modular units per complete return**. This does not calibrate individual contacts, a marked trajectory, a speed of light or the duration of a field write.

[Input trials](strand_seven.json) · [Position comparison](field_seven.json) · [Clock receipt](seven_clock.json) · [Interval calculation](seven_clock.py) · [Independent checks](test_seven_clock.py) · [Lean lemmas](SevenClock.lean)

## What the observers receive

The enrolled guide in `20261203-electric-seams-v1`, Level 202 radius 3000, seed 2026120202, has XABCDEY at 1597177767, 1597177764, 1597177784, 1597177736, 1597177739, 1597177737, 1597177742. Manifest SHA-256 is `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. Use the [Collider follow-up](strand_seven.json) with one positive charge at X, six vacancies, one fixed outward unit at X and initial internal flux zero. Supply the registered sequence XA with BC, AB with CD, DE, EY as one return. Each fresh copy stops once at a complete return from zero through six. Hold the charge there for the two terminal field writes. P and Q use separate taps and independent trials. No new trials are drawn here.

Each team sees its own sharp-site detector calibration and locally relabelled histograms. Private names are digests of the local histograms. Their source ordering is removed from the decoder. A release mark identifies the origin for each observer. At write one, absolute tap two above 1/6 detects the five tags B through Y. Its probabilities, calculated from the registered gates, increase from zero through .25000, .73527, .77586, .83326 and .84653 to .87330. The smallest increment exceeds .01327. Sorting the measured frequencies at either end gives the same order as the phase test. The original count arrays are opened for the order check only after decoding.

## Which local algebra carries that time?

Write \(U\) for one return. The seven eigenvalues \(z_i\) are distinct. The cycle average of the X launch has diagonal weights \(w_i=|\langle i|X\rangle|^2\) by geometric summation. Use decreasing weights, starting at one, and the positive first half-turn convention. On \(|i\rangle\langle j|\) the Heisenberg multiplier is \(z_j/z_i\) and the modular multiplier is \(\exp(it\log(w_i/w_j))\). Only \(i=2,j=3\) has a positive principal angle among all 21 pairs with \(i<j\). The return has angle \(f=.45217991336\ldots\) and modular gap \(g=.11835999502\ldots\). Thus \(t=f/g\).

At both panels the threshold probability contains this component with coefficient modulus above .03737. Its chord distance from all other ordered ratios exceeds .02111. Polynomial interpolation of the return translates of that threshold observable isolates its matrix unit. The adjoint and their products generate the two-level corner. On the 1,2 unit the predicted modular and actual return multipliers differ by more than 1.81. The time is specific to the selected corner and reference. These algebraic statements require access to translated tests. Seven measured probabilities do not reconstruct the unrestricted spectrum.

## Reading an anonymous stop

Take \(Y_{nk}=|\langle k|U^n|X\rangle|^2\) in the site basis, for \(n=0,\dots,6\). The absolute determinant exceeds .0000379. Solve \(Yb=(\exp(inf))_n\) before using any frequencies. P uses entries 2 and 6 of the six calibrated readings to identify the site. Q uses 1, 4 and 6. The sample mean of the complex score \(b\) estimates the phase on this window. Since \(6f<\pi\), divide its principal angle by \(g\) to date the report relative to release. This interpolation relies on the single-release orbit. A mixture of stops gives a mixture of complex scores. At return seven the score has modulus above 1.19, ruling out an unrestricted phase identity.

P reserves the first tap for the values of B, E or Y. Q reserves the second tap for the threshold. The predicted probabilities for every correct date agree within .000118. Every wrong date misses by more than .01328. The reserved comparisons use the same trials and separate taps. For the orientation control, conjugating the return preserves all position probabilities. A calibrated +i phase on X after one return would give X at two with probability .63439 against .11561 for the conjugated return. This is a proposed additional test.

## Uncertainty and reuse

The score has absolute coefficient sum below 28.831 and diameter below 19.696. A uniform probability error \(e=.000432318\) gives phase error at most \(\arcsin(28.831e)\). For each team `intervals` gives the resulting sharp-launch dates. `consensus` intersects corresponding intervals, ending at [22.81909, 23.02539]. `step` bounds the common increment directly from the sharp law with interval arithmetic.

A second calculation uses only the observed all-X result at each local release mark to constrain a common preparation, retaining the signed gates and seven-site support. For \(D=.00055\), seeing no failures on \(N=2^{25}\) independent trials bounds the launch miss probability by \(D^2\) except with probability at most \(\exp[-N(D^2-10^{-10})]\). The trace distance from the pure X launch is then at most \(D\), by the pure-reference fidelity bound. Allow \(D\) on each cycle weight. Tag probabilities change by at most \(D\) in total variation, so the complex mean changes by at most \(19.696D\). The resulting `tested_consensus` intervals stay disjoint. The common step lies in [3.63271, 4.02841]. The launch mark is available independently for this test.

For 98 site frequencies, 14 threshold frequencies, seven additional P comparisons and the two launch tests, the union bound is below .00093 including the rounding allowance of \(10^{-10}\). The source error budget presumes the same simulated preparation, calibration and independent trials per setting. Applying these intervals to marked histories needs matched triggers. It does not follow that the monitored evolution has the same modular spectrum.

The reusable `window(U, starts, launch=0)` returns a probability matrix and isolated positive candidate lines for an interval unitary in detector order. For a shorter full-row-rank window it uses a right inverse. Check each choice of modes, phase separation, score amplification and detector visibility on its own release. The Lean lemmas verify linear score transfer, separated rates and duration arithmetic. The spectral and measured comparisons are separate executable checks.

## Replay from the research repository

~~~sh
k=model/candidate_laws/reciprocal_seam_v4/research/carrier_motion
m=model.candidate_laws.reciprocal_seam_v4.research.carrier_motion
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
.venv/bin/python -B -m "$m.seven_clock" | cmp - "$k/seven_clock.json"
.venv/bin/python -B -m pytest -q -W error -o consider_namespace_packages=true "$k/test_seven_clock.py"
(cd Lean && lake env lean -DwarningAsError=true "../$k/SevenClock.lean")
~~~
