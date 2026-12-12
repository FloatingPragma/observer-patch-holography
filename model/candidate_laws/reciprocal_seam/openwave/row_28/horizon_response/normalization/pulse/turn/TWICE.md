# Two turns select the central clock up to one scale

[The phase comparison](../order/clock/README.md) and [a coherent return](../pair/README.md) test two candidates for an equal interval.

**Repeated marks need no assumed stationary positions.** In the
[order construction](../order/README.md) a flat reconstruction with
moving marks and a positive curvature reconstruction can give the same
order. Two signed comparisons of the [returning frame](README.md)
remove this ambiguity. They determine the ratio of the central
durations for any two specified intervals in the construction.
The only remaining clock calibration on that description is one
proper interval. The physical hypotheses are substantial.

[Exchange replay](twice.py) · [Two returns](twice.json) ·
[Scalar implications](Twice.lean) · [Controls](test_turn.py)

## The observations and the physical hypotheses

Use observer 0, partner and probe of the [five turns](README.md)
with the same supplied preparations and Level 202 manifests. Work
with original trial fractions. Balance at weight u is O(u) = u I/2.
For a descending quartet u,v,w,z take the triangular route

    O(u) → E(u,w,X) → E(v,z,Y) → O(z)
    E(u,w,n) = [(u+w) I + (u−w) n·σ]/4.

The larger and smaller eigenvalues of E give its tightest balanced
start and return. Choose a harmonic quartet, meaning
(u−v)(w−z) = (u−w)(v−z)/2. Then each leg is maximal. On the
middle leg the lost table has zero determinant because X and Y
are perpendicular. The two radial sign magnitudes are (u−w)/(u+w)
and (v−z)/(v+z). The positive paired exposures consequently give
a signed tangent of half the returned angle equal to

    −g(u/w) g(v/z),     g(r) = (√r−1)/(√r+1).

Only the terminal sign correlations enter the angle readout.

Use a late anchor of weight e = 1/64 and weights wⱼ = e+1/(2j)
for j = 1 through 13. Two opposite double visits prepare balance
at w₁. Each consecutive triple followed by e is harmonic. The
primary quartets have indices (1,4,5,7) and (7,10,11,13), also
harmonic. For each of these thirteen quartets the replay checks
all 24 ordered cross-axis contacts of the six signed directions
by propagating the paired exchanges. Along the two primary triangles
carry the frame through both without resetting it. On matched
copies stop at the intermediate return. If the two joint correlation
matrices are R₁ and R₂, read R₁ and R₂ R₁ᵀ for the two increments.

| Return | Fraction per original start | Cumulative Y against partner X | Relative half-angle tangent |
|---|---:|---:|---:|
| First | 0.08705357 | −0.08510656 | −0.04263061 |
| Second | 0.05408654 | −0.09360841 | −0.00426804 |

These are simulated probabilities. Finite precision would need
separate propagation through both matrices and the order comparisons.

Use a regular centred static vacuum with spatial dimension three
and lapse squared 1−K|y|². Require the following physical comparisons.

1. The indicated balances are central events in order. Each E is
   on the outgoing and incoming prompt boundaries for its two
   balances. Each opposite pair has distinct bearings. The
   six bearings agree across the comparisons and the
   cross-axis contacts are prompt. These follow under the
   [common terminal order hypothesis](../order/README.md#what-forces-a-light-path-in-the-reconstruction)
   on the represented family. A finite set of tested populations
   alone does not give the neighbouring comparisons used there.
2. Each orientation change is optical parallel transport around
   the projected geodesic triangle. Use the central reference
   aligned with the same signed bearings for departures and
   returns. A reflection of all axes is harmless. Independently
   reversing just the recorded turn would change the test.

## Why the two returns suffice

The [six-direction argument](../order/README.md#one-clock-comparison-selects-the-curvature)
forces physical perpendicularity and a physical cross ratio of 1/2
for each quartet. Label the positive radial direction X and take Y
as the positive transverse bearing. In this orientation the
[rotation formula](README.md#a-physical-interpretation-with-no-outside-station)
has sign −sign K, since both radial lengths are positive. Thus
K > 0. Write T for central proper time in light-distance units
and M(w) = exp(−√K T(w)). Harmonicity gives

    1/(M(wⱼ)−M(e)) in arithmetic progression for j = 1,…,13.

Indeed the middle reciprocal is the average of the other two for
each consecutive triple. For the weights themselves 1/(wⱼ−e) = 2j.
Hence M(u) = (a u+b)/(c u+d) on the tested grid with positive
denominator throughout the interval. This finite derivation needs
no interpolation of measurements. Under the full order hypothesis
the same fractional linear form holds on the connected domain.

The first radial optical distance is (T(w)−T(u))/2. Its dimensionless
conformal radius is tanh(√K (T(w)−T(u))/4) = g(M(u)/M(w)).
Similarly the second gives g(M(v)/M(z)). The product must equal
the measured product above. Since g is positive and strictly increasing
for ratios above one, the two ratio changes must straddle zero,
allowing equality. For either pair h > l,

    [M(h) l − h M(l)] (c h+d) = (l−h) [b+c h M(l)].

So within each quartet the two values of b+c h M(l) also straddle
zero. **Both** h M(l) from the first quartet strictly exceed
**both** from the second. A nonconstant linear function cannot
straddle zero on two separated intervals. Thus b = c = 0.
[Lean](Twice.lean) checks this final implication. It follows that

    √K [T(l)−T(h)] = log(h/l).

This establishes the logarithmic central clock in horizon units
on the tested grid. On the full order domain it also fixes the
stationary interpretation of every normalized sign by its tightest
balanced start and return. The absolute origin cancels. An independent
proper duration Δt in seconds would give Λ = 3 [log(h/l)/(c_light Δt)]².
Neither the comparison order nor the angle readings by themselves
select a proper second.

**Why ask for two?** The control uses two identical half-exchange
triangles. One has radial half coordinates 1/3 and 1/3. A fractional
linear clock with nonzero offset and denominator slope can instead
give 1/2 and 2/9. Its first tangent is exactly the same −1/9.
The second gives about −0.002529 instead of −1/9. The control is
a different choice of harmonic weights from the primary grid.

## A check with no clock calibration

If the full order correspondence holds, one conjugate 1234 word
reduces the balanced weight by cos⁴(h/2). The elapsed central
light-distance in horizon units must be −4 log cos(h/2), the same
prediction as [the independent five-turn test](README.md#the-clock-test-and-the-missing-scale).
With the two catalogue settings this requires a ratio near 81.
The chronological relay gives one. Its full duration cannot serve
as the interval between these balances on a common linear calibration.

From RER run

~~~sh
d=model/candidate_laws/reciprocal_seam/openwave/row_28/horizon_response/normalization/pulse/turn
m=model.candidate_laws.reciprocal_seam.openwave.row_28.horizon_response.normalization.pulse.turn
.venv/bin/python -B -m "$m.twice" | diff - "$d/twice.json"
(cd Lean && lake env lean -j1 -DwarningAsError=true "../$d/Twice.lean")
~~~
