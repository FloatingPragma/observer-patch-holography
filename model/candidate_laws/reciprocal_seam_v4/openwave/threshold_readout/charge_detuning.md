# Which price do the two reports see when they meet?

**One live cut suffices.** On the two [charged flights](connected_scale.md)
we recover g = π/4 at the encounter. One unit of circulation lets the same
detector also recover χ = 1/108. Raising χ by 25% only for an active encounter
changes the final order frequency by less than .00002. The local detector
resolves the full increase.

[Readings](charge_detuning.json) · [Calculation](charge_detuning.py) · [Independent checks](test_charge_detuning.py)

## What the balanced test misses

Keep the 200 holders, launch envelopes, exterior, waits and priority order
of [the balanced comparison](connected_scale.md#one-charged-launch). These
are simulated follow-ups on Level 4, seed 2026120113, release
`20261203-electric-seams-v1`, manifest SHA-256
`c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`.
At zero circulation the electric term on the path is 796χ times the
identity. For equal durations, fixed exterior and this inventory, **every**
probability within that sector is unchanged for every χ. A second pitch
or sign reading within it cannot identify χ. Comparing to another sector
or a branch with a different electric exposure falls outside this argument.

After the same preparation add integer u on the bridge 4927 → 4925,
indices 99 and 100. Close the [loop](../rest_reference/step.json) through
4917, 4919, 4918 and 4924 back to 4927. Every count has a relative right
price f = χ[(u+2)²−(u−2)²] = 8uχ. The return cost is common to the two
placements. A unit is the smallest nonzero integer setting on this one
active cut. Hold the loop for 415 continuing counts, then undo it before
detector alignment. Preparation, loop insertion and removal, and alignment
are supplied operations outside the flight. Raw terminal readings omit
alignment. No intermediate test is made on the copies used for flight.

## A prediction from the first count

The bridge first exchanges at count two. On the first count its two
sides evolve separately. The colour probe cannot yet reach either end.
On stopped copies compare the two lower placements including the electric
writes. With complex amplitudes A on 99 and B on 100, record the plus
and quarter-turn frequencies, assigning half weight outside the pair.
Subtract 1/2 from each and form Z from the two answers as real and imaginary
parts. This measures Σ conjugate(A) B summed over matching spectators.
Use the same phase standard and no unreversed location mark.

    Z(u) = exp(−if) Z(0),     χ = arg[Z(0) conjugate(Z(1))]/8  for |8χ| < π.

At incoming label d = .48 the two readings move from (.445941,.500264)
to (.446109,.504264). Their angle gives 1/108. Use it with the registered
exchange, preparation and timing to propagate the other launch at u = ±1.
During active visits exponentiate the electric and exchange terms together.
The predictions .397302 and .544882 agree with the two direct order readings
to 10⁻¹². This is a transfer check within a known model. Both settings have
been explored.

| Incoming d | Balanced or χ = 0 | u = +1 | u = −1 | +25% everywhere, u = +1 | +25% on bridge meetings only, u = +1 |
|---:|---:|---:|---:|---:|---:|
| .48 | .187872 | .137443 | .240448 | .138576 | .137451 |
| 25/24 | .518431 | .397302 | .544882 | .395900 | .397320 |

The entries count a lower to the left of the probe per original launch.
At absolute probability error 10⁻⁸ the error on f is below 5.3 × 10⁻⁷ by
two angle disks of radius √2 × 10⁻⁸ about signals of magnitude above .054.
After centring the electric step each count's generator error is at most
half that error. Integrating the difference of the two unitary evolutions
and telescoping 415 counts bounds the resulting sharp probability error
by .00011, with all other parameters fixed. A price χ + π/4 gives the
same first-count readings but .563676 at d = 25/24, u = +1. The whole
turn changes the active visit.

## Measure both coefficients at the encounter

Choose 41 sweeps from the incoming distance of 54 links and the two
[isolated speeds](connected_scale.md#an-independently-calibrated-scale)
near 1.31 links per sweep. Stop fresh copies at counts 206 and 207, just
before and after the next bridge visit. Retain the event that the two
ends carry the lower and the marked colour in either order. The event
commutes with the active matching. No other contact can alter it during
this visit. Its frequency is only .0000942 to .0001060 for the two u = +1
launches. Keep misses as zero.

Write A for lower left, B for lower right **within this event**. Measure
four joint probabilities per launch on separate copies, with the same
transported interchange for each sign.

    L = |A|²,   R = |B|²,   O = |A−B|²/2,   Q = |A−iB|²/2.

Up to a common term the two-place generator is g(I−X) + f |right⟩⟨right|,
where X interchanges the two reports. The [active energy identity](inverse.md)
gives 2g ΔO + f ΔR = 0, including the probability of the event. When ΔR
resolves, c = −ΔO/ΔR = f/(2g) is free of rotation aliases. This still
allows an unknown g. The following rotation fixes it on a stated branch.

    x = L+R−2O,   y = 2Q−L−R,   z = L−R,   h = √(1+c²).
    a = (z−cx)/h,   b = y.

The three coordinates rotate about (−1,0,−c)/h. The two perpendicular
axes (−c,0,1)/h and (0,1,0) have that cross product. Thus with primes
denoting after the visit,

    θ = atan2(a b′−b a′, a a′+b b′) modulo 2π,
    g = θ/(2h),     χ = gc/(4u)  when u ≠ 0.

This uses g > 0 and 0 < 2gh < 2π. An extra rotation changes the inferred
g. Without the branch only the ratio and rotation modulo a turn follow.
The plane projection must be nonzero, guaranteed here by ΔR. The
derivation applies also to a mixture with matching spectator dynamics
and the same two-place gate. At u = 0 the rotation yields g alone.
The unit width of the ideal [balanced exchange crossover](connected_scale.md#an-independently-calibrated-scale)
follows in its d coordinate for this recovered g. It is a property of the
exchange calculation.

As a detector control add χ E²/4 only on the active bridge when these two
marked reports meet. At u = 1 this adds χ/4 on the left and 9χ/4 on the
right. Retain even the common part within the event since it can interfere
with other events in later flight. This changed rule leaves the first-count
reading and every isolated flight unchanged. The recovered bridge χ rises
to 1.25/108 on both launches, just as for the separate change everywhere.

In all balanced, signed unit and +25% tests |ΔR| exceeds 10⁻⁵. Interval
propagation with independent errors up to 10⁻⁸ per joint probability gives
.7838 < g < .787. At nonzero winding the registered χ lies inside
(.0088,.0097), and both changed prices inside (.0111,.0121). These are
sensitivity requirements on calculated probabilities. The small meeting
frequencies make that accuracy demanding. Preparation, visibility and
clock alignment errors are outside this budget.

An even smaller comparison uses R and O alone. At u = −1 both settings
give χ/g = c/(4u) in (.011745,.011833) at the same precision. Their ratio
differs from one by less than .8% with no angle branch or quadrature
calibration. At u = +1 the corresponding interval (.01126,.01232) remains
disjoint from (.01422,.01526) for the selective control. This assumes the
two-term generator and the stated exchange sign convention.

The two incoming scales label different launches of the probe against
one charged target. They do not resolve the momentum transfer at the
meeting. This detector distinguishes a change in local interaction from
a change in transmission. It finds a common local price. An intrinsic
variation with scale and a link to the lightest charged excitation remain
open for OW-23.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.threshold_readout
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
.venv/bin/python -B -W error -m "$m.charge_detuning" --mounted
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_charge_detuning"
~~~

Omit `--mounted` to use the pinned guide. The tests also compare every
input on a six-holder guide to direct exponentiation.
