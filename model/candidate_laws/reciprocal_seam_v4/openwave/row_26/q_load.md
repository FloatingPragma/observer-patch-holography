# Two phase pulses test which energy the controller must supply

**2a · The same single-pulse readings give two different predictions
for a joint work measurement.** At .001 error per signed electric mean,
the predicted ratio of two mixed costs is within .00201 of zero for the
centred action and between −.0642 and −.0247 for the principal oscillator
generator. An independent ratio measurement accurate to .01 would
separate them. The work measurement remains open.

[Readings](q_load.json) · [Replay](q_load.py) · [Independent spectral and
meter controls](test_q_load.py) · [Algebra in Lean](QLoad.lean)

## The held comparison

Use the [Q material release](q_release.md), Level 202 r3000, shot 0,
seed 2026120202, release `20261203-electric-seams-v1`, manifest SHA-256
`4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`.
As in [the phase calibration](q_action.md), prepare the four closures'
field means on fresh copies with common covariance under the declared
[c4 quantization](../../../reciprocal_seam/SPEC.md#declared-construction).
Hold charges. Add 1597170000 to link addresses.

Use AB (7764→7784) with either 7413→7458, called remote because it
shares no face with AB, or CD (7736→7739), which shares one. Both
pairs have disjoint endpoints. Apply the supplied phases exp(−iσsᵢEᵢ)
at handoff with no intervening free write. On fresh trials choose
each sign independently. Let W be the controller loss from before to
immediately after both pulses, before the next field write. This matches
protocol appointments without a shared physical clock. Compare

    J = [W(+,+) − W(+,−) − W(−,+) + W(−,−)] / 4.

All costs depending on just one sign cancel. To identify J with the
field prediction requires accounting for every other mixed cost,
including switching, interaction terms left at an endpoint and work
stored elsewhere. Use a common transfer across both pairs. Its scale
cancels in J_remote / J_shared. A resolved denominator is essential.

## Predict J using one pulse at a time

The simulated follow-up uses sᵢ = 1/6, with the AB scale s > 0
calibrated on material copies. Record half the electric mean under
the minus pulse less half under the plus pulse at each listener's next
three free field writes. The half differences at AB are independent
of closure.

| Source | Write 1 | Write 2 | Write 3 |
|---|---:|---:|---:|
| Remote | 0 | 1/9 | 47/162 |
| CD | 1/2 | 2/3 | 11/27 |

For either source j, divide its response at AB by AB's response at j
at the first nonzero lag to infer g = sⱼ/s. Both give one here. This
requires reciprocal propagation, a common electric scale and stable
phase settings between single and paired trials. Reversing one pulse
and changing the two gains independently tests the calibration.

With C face-by-seam incidence, write D = h² Cᵀ A⁻¹ C. A positive
pulse adds −κsⱼ C eⱼ to integrated magnetic flux. The field recurrence
therefore gives r₁,r₂,r₃ on any receiving link as the corresponding
entries of κsⱼ/h times D, 2D−D², 3D−4D²+D³. The combinations

    m = r₁,    n = 2r₁−r₂,    t = 5r₁−4r₂+r₃

isolate the first three powers. In units of s the predicted mixed cost is

    J*/s = m,        Jlog/s = (κsⱼ/h) [D f(D)]_{AB,j}.

Indeed the magnetic square has coefficient χ = h/(2κ) in H*. The
mixed sign average retains twice its cross term. The principal
[oscillator generator](q_generator.md) weights each mode by
f(x) = ∫₀¹ du/[1−xu(1−u)]. The pulse lies in the curl space so
the static price drops out. The four paired sign settings on each closure
give J* = 0 and 1/12. Without calibrated phase transfer to the field,
the absolute comparison to material action would require another test.

## Bounds without choosing the unseen exterior

For the two-link matrices of measured moments use the j→AB cross
entry and diagonal entries |g| times AB's self response and the
absolute value of j's self response, after taking each power.
These are the corresponding compressions scaled by κ|sⱼ|/h with
the j axis reversed for negative g. If 0 ≤ R ≤ c M, polarization
bounds its cross entry by −c M[−]/4 and c M[+]/4, where M[±] is
the quadratic on (1,±1).

* Two writes suffice on the complete [area-weighted chart](../../../../../Lean/Screen/AreaWeightedFaceStep.lean#L201-L212),
  where 0 ≤ D ≤ I. The remainder of xf(x) after x+x²/6 lies between
  x³/30 and 2x³/45 by the integral. Thus xf(x) = x+19x²/90−R(x)
  with 0 ≤ R(x) ≤ 2x/135 by [completing the square](QLoad.lean).
  Polarizing with M the first moment gives remote Jlog/s between
  −59/1620 and −17/1620.
* Three writes suffice even under the weaker bound D ≤ 4I/3 from
  face degrees. The positive remainder after x+x²/6+x³/30 is at
  most x³/60. Polarizing with the third moment gives remote Jlog/s
  between −2611/77760 and −47/2880 and shared Jlog/s between
  10853/19440 and 11137/19440.

For error ε in each signed mean the moments can miss by ε, 3ε, 10ε.
At the nominal equal gains, |g−1| ≤ 2ε/(r−ε) where r is the absolute
reverse response used for calibration. Each three-write endpoint
costs at most 2ε + |g−1| (|t_AB,self|+10ε)/240 in units of s.
Dividing the resulting intervals gives the opening bounds.

## Can two separate meters supply that bill?

If the two unitary **implementations** commute, and each acts trivially on
the other controller's meter, the final sum of separate meter readings
has expectation F(σ)+G(τ) on a fixed initial preparation. Move the
opposite implementation past each meter and cancel it. This works
even with initial correlations. [Lean](QLoad.lean) checks the operator
identity and the zero mixed contrast. Commuting ideal field pulses
alone do not imply these hypotheses on their implementations.

Under this separate accounting and no other mixed cost, the remote
experiment admits the centred prediction and excludes the principal
one. The shared control excludes **both**. An interaction store or
feedback before the meter readings can evade that restriction. The
[AB switch](../row_15/q_flip.md) tests a different missing payment.
The field responses here determine neither the controller's physical
implementation nor a proper time or the remaining
[source budget](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/SourceWeighing.lean).

Run `python -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.q_load`
from the repository root.
