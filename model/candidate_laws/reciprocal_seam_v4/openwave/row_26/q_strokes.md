# Can the existing two field updates balance the same costs?

**Yes, with the centred reading at complete records.** A nonnegative generator
for each part of the update gives every observed return, both material
price changes and zero net switching work over a closed free write.
The [lower bound for continuous oscillators](q_clock_cost.md) assumes one
stationary generator. A controlled switch changes that hypothesis.
The construction below tests consistency. The record of an actual
supplier remains missing.

[Exact contrasts](q_strokes.json) · [Replay](q_strokes.py) ·
[Independent tests](test_q_strokes.py) · [One-mode proof](QStrokes.lean) ·
[Why a halfway reading matters](q_lift.md)

## 2a · What is already in the field update?

Use the [registered sharp closures](q_release.md), Level 202 r3000,
release `20261203-electric-seams-v1`, seed 2026120202, shot 0, manifest
SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`.
Count one continuing free field record at each participant from the
agreed handoff. On separate copies the teams compare the electric
readings E at entry and the integrated magnetic readings after the write.
For the quantized pulse trials use the displacement means with common
covariance as in [the phase comparison](q_action.md). A difference of
quadratic expectations then drops the common fluctuation term.

Write y=A⁻¹ᐟ²Φ, K=hA⁻¹ᐟ²C. Use χ=h/(2κ)=1/108. The
[free discrete field action](rail_work.md) gives two ordered updates,

    v = y − K E,           E′ = E + Kᵀ v.

The [centred quadratic](q_action.md) is
H*(E,y)=χ(‖E‖²+‖y‖²−⟨KE,y⟩). On entry replace y by v+KE,
on exit use E′ and v. Both yield χ(‖E‖²+‖v‖²+⟨KE,v⟩).
This also holds with symmetrized products. It agrees with the
registered electric price on zero magnetic inputs.

For a possible interpolation normalize the interval to one and supply
a fraction 0<a<1. Generate the first update with H_E=χ‖E‖²/a for
duration a and the second with H_M=χ‖y‖²/(1−a) for duration 1−a.
The bracket of E with y is (κ/h)Kᵀ, so integration gives exactly
the two updates. At complete records use H* for the energy comparison.
Under instantaneous switching at unchanged coordinates the three
predicted work terms are

    H_E(E) − H*(E,y),    H_M(v) − H_E(E),    H*(E′,v) − H_M(v).

Their sum is zero on every input. This statement concerns free
propagation only. It excludes work to prepare, pulse, release,
measure or replace the endpoints. It also does not pay for a change
of material matching. A controller able to make these changes and
recover work would require an independent demonstration.

## Two different experiments discriminate the payments

Use equal durations for the table. For electric additions on AD,
measure the [mixed half difference](q_cross_cost.md) for a +4
transfer on AB, 1597177764→1597177784. For two calibrated ±1/6
pulses use the [four-sign contrast](q_load.md) with AB. These
contrasts have different normalizations. The pulse entries apply
on all four sharp orders.

| Comparison | At entry and exit | Electric part | Magnetic part |
| --- | ---: | ---: | ---: |
| Gain L | 1/9 | 2/9 | 38/243 |
| Compensated Γ | 0 | 0 | 58/243 |
| Combined J | 19/27 | 38/27 | 260/243 |
| AB with itself | 1/4 | 0 | 1/2 |
| AB with CD | 1/12 | 0 | 1/6 |
| AB with 7413→7458 | 0 | 0 | 0 |

The same-link test combines two phase settings on one input.
Dividing its endpoint contrast by (1/6)² gives B=9. The gain
comparison gives 81d=9, and the combined drive gives 9d_J=19/3.
All three agree without extra mixed work at the complete records.
Γ gives the sharpest intermediate control. It costs zero at both ends,
but the magnetic change of 58/243 would require a payment and recovery.
For AB with CD the predicted changes are −1/12,+1/6,−1/12.
Two separate additive meters cannot supply the shared term without
another interaction. A second contact with no common face is a null
control.

## What the observers cannot time

In this family of two pure squares the updates fix the products aH_E
and (1−a)H_M on the moving modes. Each generator vanishes on one
coordinate subspace. Scalar and central additions require a separate
phase convention.
Even the unitary product exp[−i(1−a)H_M] exp[−iaH_E] is independent of
a, including phase with the same scalar convention. Any sequence
of instruments confined to complete writes therefore has the same
record probabilities for all a, including comparisons with a coherent
idle arm. A meter coupled during a part of the write would change
the available instruments.

**Why give the two parts equal durations?** Within this two-part
constant-generator family, that choice minimizes the largest generator
value relative to H* over arbitrary nonzero real displacements.
Complete the square on each side,

    H*/χ = ‖y−KE/2‖² + ‖E‖² − ‖KE‖²/4
          = ‖E+Kᵀv/2‖² + ‖v‖² − ‖Kᵀv‖²/4.

Taking a largest singular vector and cancelling the corresponding
square attains the two extrema. The larger ratio is therefore

    max(1/a,1/(1−a)) / (1−‖K‖²/4).

Here ‖K‖²<4 by the [face bound](q_generator.md). The extrema concern
all displacements. They need not occur among these launches. Equal
durations are a choice within the stated class. No preferred clock,
rest mass or physical stress follows from this optimization.

Run `python -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.q_strokes`
from the repository root.
