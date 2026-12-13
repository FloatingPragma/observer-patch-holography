# Does the stationary beat weigh the moving charge?

**The seven-holder comparisons reject one direct identification.** Suppose the two signals are the positive and negative energy branches of one relativistic particle. Use the measured translation phase as momentum and the phase per sweep as energy, up to common choices of units and zero. Two measured currents then require 1/c² above **1.3257**, while the stationary beat requires it below **1.2752**. Both the mass and the speed scale c are free in this test.

There is an exact mass shell in different variables. Sines of the two phases give ℰ² = M² + P² and the measured speed is P/ℰ. That relation determines a useful description of the propagation on this guide. [Two separated signals](equal_energy.md) and [four with zero total momenta](reflected.md) exclude assigning the joint phase from the additive sine totals alone on a separate neutral guide. Whether those quantities are conserved in collisions remains open.

[Calculation](shell.py) · [Inputs and predictions](shell.json) · [Independent tests](test_shell.py) · [Impulse and current](force.md) · [Localized stationary beat](local_force.md)

## What the same holders can compare

Use the Level 1 route 23, 20, 78, 37, 39, 36, 10. One lower among six colours moves on the path. A second lower is held at 0 outside it. Use the same boundary account and bypass as in the [force experiment](force.md#which-observers-and-which-impulse). Repeat the two alternating visits. One sweep is two continuing counts of each participant, including waits. One cell is two links. The following records come from simulated follow-ups, with a fresh copy per stop and analyser.

1. **Translation.** On the extended preparation with electric offset u, compare amplitudes at 78 and 39 after a sweep. The argument of their measured complex overlap gives the cell phase K in (−π,π]. A stationary launch at zero offset fixes the origin. The test uses the branch reached from zero without wrapping.
2. **Velocity.** On balanced copies prepared in the [resolved mode](force.md#weigh-the-mode-with-ordinary-charge-frequencies) at the corresponding phase, take the lower frequency at 39 after count two minus that after count one. This is the flux J across 37–39. Divide by the initial total lower frequency A at 78 and 37. The velocity is v = J/A in cells per sweep. Using the current of the directly pushed superposition would change the test.
3. **Relative phase at zero momentum.** On a sharp launch at 78, use the [same four-site analyser](local_force.md#a-sharp-pulse-checks-the-phase-without-a-moving-reference) at counts zero and two. The argument of the final cross reading divided by the initial one has magnitude π. The two projections sum the zero-momentum components of one complete impulse response. Both end guards remain dark.

| u | K | J | A | v |
|---:|---:|---:|---:|---:|
| 1 | −.296296 | −.042610 | .291801 | −.146025 |
| 2 | −.592593 | −.083419 | .297631 | −.280277 |
| 3 | −.888889 | −.119604 | .302801 | −.394994 |

All three measurements concern the same registered contact and lower inventory. The interpretation as branch velocities and a zero-momentum separation uses the alternating continuation of the interior contacts with no boundary reflection in the observed region. The two finite releases and the comparison of their readouts do not realize an infinite guide. No continuum momentum spectrum or long-time wave packet is inferred on seven holders.

## A test with no prior mass

For the proposed identification, let the two phases per sweep be a common constant plus or minus

    R(K) = √(m² c⁴ + c² K²),    m > 0,    c > 0.

Here c is in cells per sweep and m is the inertial coefficient in these units. The candidate must identify the measured signed current with the group velocity of the branch. The hypothesis fixes one rest frame, one common phase origin and one velocity conversion. Opposite energies are an extra hypothesis. A pair of unrelated lines need not obey it.

For either sign of the energy, X = 1/K² and Y = 1/v² satisfy

    Y = m² X + 1/c².

At rest the shortest angular separation Δ of the two signals cannot exceed 2mc². The unobserved number of whole turns can only increase the smallest possible positive rest phase. Thus 1/c² ≤ 2m/Δ.

Use offsets 2 and 3. Let superscripts l and h mean the lower and upper ends of an interval. Subtract the two lines and use the measured separation to get necessary bounds

    m² ≤ B = (Y₂ʰ − Y₃ˡ)/(X₂ˡ − X₃ʰ),
    1/c² ≥ Y₃ˡ − B X₃ʰ,
    1/c² ≤ 2√B/Δˡ.

The table uses an absolute error ε = .00001 per probability. Positive and negative pushes give slightly different budgets since the prepared waves have different finite normalization.

| Offsets | Maximum m | Lower bound on 1/c² from currents | Upper bound from beat | Outcome |
|---|---:|---:|---:|---|
| +2, +3 | 2.002816 | 1.325742 | 1.275124 | Separated |
| −2, −3 | 2.001841 | 1.332671 | 1.274503 | Separated |
| +1, +2 | 2.003983 | 1.275271 | 1.275867 | Inconclusive by this bound |

No inferred g, χ or M enters this comparison. A simulated control replaces only the two terminal currents with those of the proposed law at m = 2 and c² = π/4. It passes. The offsets were examined after the data were available.

**Without the opposite-energy assumption.** At the tighter precision ε = .000001, compare all three positive offsets on just the moving branch. The slope m² allowed by offsets 1 and 2 lies in [3.99783, 4.00113]. Offsets 2 and 3 give [3.99355, 3.99677]. These intervals are disjoint. This second test needs no stationary phase. Both exclusions concern an exact relativistic dispersion in the stated variables over these finite offsets. They leave open a small-momentum approximation and any independently justified change of variables.

### Precision assumptions

For a complex overlap z obtained from the four real probabilities, the complex error is at most 2√2 ε. With this disk clear of the origin, the angular error is at most asin(2√2 ε/|z|) about the supplied centre. Apply it once to K and twice to the stationary comparison. The latter gives Δ ≥ π − .000227 at the coarser precision. Taking the shortest angular distance remains valid across the phase cut. The errors in J and A are each bounded by 2ε. Compute X and Y = (A/J)² with adverse endpoints, then bound the slope by dividing the two interval differences. The [receipt](shell.json) uses unrounded centres. These are conditional error budgets, including preparation, drift, calibration and any discrepancy from the specified mode at the programmed phase. Nominal matching of clocks and phases alone would not certify these errors.

## What relation does the registered exchange obey?

Let 0 < g < π/2. The [two-contact symbol](local_force.md#why-this-measures-a-branch-curvature) gives the phases relative to the uniform signal,

    W₋ = 2g − 2 asin(sin g cos(K/2)),    W₊ = 4g − W₋.

Remove the common phase 2g−π. The remaining multipliers are exp(∓iE) with

    E = π−2g+W₋,    cos(E/2) = sin g cos(K/2).

This is a choice of lift. Define

    P = 2 sin(K/2),     ℰ = 2 sin(E/2)/sin g,     M = 2 cot g.

Squaring gives **ℰ² = M² + P²**. Differentiation gives dE/dK = P/ℰ, exactly the lower branch current. The other current has the opposite sign. For the registered rate M = 2. Changing only g to π/6 gives M = 2√3.

The replay recovers g from the **one-count** localized beat, M separately from the **two-count** sharp locations, W₋ and W₊ from the extended interference rates, and v from the charge transfers. At u = 3 it obtains P = −.859913, ℰ = 2.177028 and v = −.394994. It checks all six signed offsets and the changed-contact control. The nonlinear energy uses the chosen phase centre. Successive translation phases add modulo a full turn, whereas the sine of a sum generally differs from the sum of the sines. A shell written this way does not establish a conservation law for collisions, an absolute rest price or a universal physical speed.

### Exact mismatch on the positive-curvature branch

Even at the level of the exact dispersion there is a sharp distinction. Write t = M/2 = cot g. Matching curvature at zero fixes m = M. Assigning the positive-energy branch to W₋ then requires Mc² = nπ−2g for an integer n ≥ 1. Therefore

    1/c² ≤ t / atan(t) < 1 + t²/3.

The second inequality follows since atan(t) − 3t/(3+t²) starts at zero and has derivative 4t⁴/[(1+t²)(3+t²)²]. But at p = |K|/2 in (0,π/2) the observed current gives

    1/v² − M²/K² = 1 + t² [1/sin²p − 1/p²] > 1 + t²/3.

The bracket increases from 1/3. Its derivative is positive exactly when sin³p > p³ cos p. For a proof multiply the derivative of 3 ln(sin p/p) − ln cos p by p sin p cos p. The result p(1+2cos²p) − 3sin p cos p starts at zero with derivative 4sin p (sin p − p cos p) > 0. This proves the claim for every nonzero interior momentum on that continuation, independent of the finite discrimination above.

## Replay

Use release `20261203-electric-seams-v1`, Level 1 seed 2026120113, manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. The receipt pins both input files. Add `--mounted` to the shell command to check the mounted source.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.rest_reference
.venv/bin/python -B -W error -m "$p.shell"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_shell" "$p.test_local_force" "$p.test_force"
~~~
