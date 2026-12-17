# Holding the modes fixed and changing the clock reference

**2a · Local readings.** Both P and Q see a positive phase advance of the selected electric return line. On the same ordered modes, the modular log gap is positive for the G launch and negative for the blinded preparation. The 120 binary frequencies suffice to establish the difference.

**2b · Common time.** The [motion comparison](rail_tomography.md) dates the blinded trials using [separate G-reference clocks](rail_clock.md) on matched triggers. A clock defined by averaging the unknown source itself would give a different signed parameter. The chronological order of the visits is unchanged.

[Receipt](rail_reference.json) · [Interval checks](rail_reference.py) · [Independent tests](test_rail_reference.py) · [Blinded counts](rail_blind.json)

## The fixed comparison

Use `20261203-electric-seams-v1`, Level 202 radius 3000, seed 2026120202, manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. This is a calculation on the two simulated follow-ups with the same eleven enrolled sites, fixed exterior, signed contact law and calibrated third-write G detector. G is 1597177767. P reads seam 1597177765–1597177786, Q seam 1597177412–1597177456. Use no preparation key, held position counts or reserved \(+i\) trials.

Keep ranks 1 and 8 as determined by the G-reference experiment. These are the fifth and sixth modes in ascending principal eigenphase order. Let \(\Pi_i\) project onto a return mode, \(q_i\) be its weight on the unknown launch and \(P_G\) the G question. Distinct return multipliers remove the cross terms in the cycle average. The \(q_i\) are therefore the weights of this reference, irrespective of any coherences in the starting preparation. Changing the order of the two modes reverses both the Heisenberg and modular phases and leaves their ratio unchanged.

## What is measured

1. Apply the [120-rate inverse](rail_tomography.md) to all eleven projections. For the sign test score \(\Pi_1\) and the contrast \(\Pi_8-\Pi_1\) directly. The lower bounds on the contrast are .000108 at P and .000694 at Q. Compute \(g'=-\log(1+(q_8-q_1)/q_1)\). The intervals intersect within [−.03995, −.01043].
2. Use the same two questions, free or initially sign reversed, over all 1024 delays each. A least-squares score for the same two projections narrows the common interval to [−.02530, −.02203]. The extended calculation includes the 120 readings. It is a precision check, with no additional trials.
3. Measure the real and imaginary components of \(\Pi_1 P_G\Pi_8\) with the 111 selected free rates alone. At each panel the modulus exceeds .00464. Score its one-return translate using just the remaining 913 free rates. The angle of the complex ratio lies within [.20532, .21525] on the common intervals, consistent with the calibrated signed line at .21063727 radians. The two quadratures at one mark use the same counts. The two marks use disjoint delay lists.

On this corner the old gap is \(g\in[2.29797,2.30069]\). With the same principal Heisenberg phase \(f\), the parameters are \(f/g\) and \(f/g'\). The latter lies within [−9.767, −8.117] and its ratio to the G parameter lies within [−104.40, −90.85]. The smallest positive solution of the exponential equation uses \((f-2\pi)/g'\), between 239.90 and 275.79 modular units. It lies outside the positive first-half-turn convention. The conclusion concerns these ordered modes and these references. It does not rule out clocks on other modes or imply reversal of the recorded history.

## Uncertainty and replay

The interval inverse certifies the short scores. For the other fits, the Frobenius norm of the residual operator is below \(10^{-9}\), checked on the calibrated operators independently of all rates. For coefficient vector \(a\) excluding normalization, allow \(s\|a\|_2+10^{-9}\|a\|_1+10^{-8}\). Use \(s=.000068\) for the four short sign-test scores and \(s=.00009\) for at most 64 other scalar scores. With \(2^{30}\) trials per setting the union bound is below .000394, conditional on the common preparation and apparatus. Include the separate G calibration failure when comparing the two references. The independent tests check the maps on a known sharp launch and a coherent mixture.

~~~sh
k=model/candidate_laws/reciprocal_seam_v4/research/carrier_motion
m=model.candidate_laws.reciprocal_seam_v4.research.carrier_motion
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
.venv/bin/python -B -m "$m.rail_reference" | cmp - "$k/rail_reference.json"
.venv/bin/python -B -m pytest -q -W error -o consider_namespace_packages=true "$k/test_rail_reference.py"
~~~
