# What would a separate clock on the companion resolve?

**A vacancy comparison completes an additive test on N. The ordering
of N and P can still reverse at identical readings.** A linear electric
phase can reproduce a charge-dependent clock signal exactly, even
with independently chosen exposures at every site.

[Calculation](clock_split.py) · [Results](clock_split.json) ·
[Native and planted checks](test_clock_split.py) · [Companion ambiguity](companion_gap.md)

## 2a · A third comparison on the same end pair

Use [the two parked references](../row_23/scale_probe.md) on the
[held ten](nine_meter.md) of Level 202 r7904, release
`20261203-electric-seams-v1`, manifest SHA-256
`c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`.
Use zero exterior, parked faces and matching electric cuts in thirds.
Keep exchanges 7 and 8 held, including their electric waits. Holders
1557806850 and 1557806862 (8,9) start with X,U where X is lower L,
positive colour C or vacancy V. For V move the L at 8 of the L reference
to the [extra parked vacancy](../row_14/mobile_charge.md) at 1557806145
before release, updating all crossed fields. This uses eleven holders.
Keep the added link parked in all panels. Its reading into the first
of the ten is E₋₁ = −3 for the parked L in V and zero otherwise. The
extra electric price 4 × 9/108 in V gives a common phase to both orders.
Zero exterior refers to the enlarged path. If summing only over the
ten, include −τ₀E₋₁ in the sum by parts for ∑ τᵢqᵢ below. It vanishes
for an exposure only at 9 and is common to both orders otherwise.
The wiring is archived. L and C reuse simulated [sign records](../row_23/scale_probe.json).
V is a new predicted follow-up requiring a calibrated vacancy and an
analyser preserving upper versus vacancy coherence.

Read the full exchange sign including its electric write. Count four
continuing writes A…D, then read the sign again. Let z be the mean
product of the two signs plus i times the mean on copies giving X at
9 the phase −i just before the last sign. Keep all attempts.
The two orders differ only on 8,9 and cut 8, which changes from
zero to −qₓ with q = (−3,1,0). The swapped branch accumulates an
extra electric price 4χqₓ² with χ = 1/108. Thus the residual on the
short phase branch is

    dₓ = −arg[z exp(4iχqₓ²)].

V predicts z = 1. Native d values vanish to within 2 × 10⁻¹².
This is a check of the parked wait. Both orders use the same clock.

## What an additional exposure could identify

Suppose an extra calibrated exposure on **9 only** adds a phase price
r per label above vacancy and λE₈/3 on its incoming cut. These are
hypotheses on a detector. The registered wait supplies no such separate
clock. Assume the same coefficients on all panels, residuals within
(−π,π) with room for errors, no other phases and additive stock prices.
Then dₓ = rₓ − r_U − λqₓ/3. The three readings fix

    r_U = −d_V,     A = r_L + 3r_C = d_L + 3d_C − 4d_V.
    N = 2A + r_U,    P = 2A − r_L + 2r_U.

N and P here denote **only additive contributions** above nine vacancies.
All three readings enter N. For nonnegative stock prices with unrestricted
λ, P fills [A + 2r_U, 2A + 2r_U] since r_L can take every value in [0,A].

The planted (L,C,U,λ) settings (.040,.012,.003,.009) and
(.001,.025,.003,.048) both return d = (.046,.006,−.003). Both give
N = .155, yet P is .118 or .157. On the actual [zero-delay port](nine_meter.md#one-terminal-reading)
an additional such pulse before the analyser multiplies the complex
contrast by exp(−.046i), raising the +i rate by .00033523 in **both**
settings. This tests sensitivity without selecting the assignment.

For error ε per joint sign probability the phase error is at most
e = asin(4√2 ε) at unit visibility. With ε = 10⁻⁶ and the
[independent χ interval](../row_23/turn_scale.md), errors are below
.000099 on N and .000104 on the P upper endpoint
(17e and 18e respectively plus 96 times the χ error).
A planted charge phase in the earlier sign data gives N = 0, but
a quadratic phase .15(E₈/3)² gives an apparent N = .4. Thus nonlinear
electric contamination must be calibrated separately.

## 1 · Why more clock profiles and field work alone cannot decide

For arbitrary exposures τ consider a possible additive response

    ∑ᵢ τᵢ r(labelᵢ) + (λ/3) ∑ᵢ (τᵢ₊₁−τᵢ) Eᵢ.

On this balanced path qᵢ = Eᵢ − Eᵢ₋₁ at each visit, including after
[booked swaps](../../SPEC.md#the-local-comparison). Summation by parts
makes the entire operator invariant under
r ↦ r − ξq/3, λ ↦ λ − ξ. This holds even during coherent evolution.
The test checks every site coefficient on all 1,260 ten-stock charge
layouts. A sharp booking changes E by δ, so the squared field change
δ(2E+δ) is unchanged under the reassignment, even as it takes seven
different values at the end. Any field-work rule depending only on
those same charges and field histories has the same limitation.

### Does the calibrated field work fix λ?

On the separate Level 202 r3000 [BC test](../row_26/rail_work.md), the
quadratic invariant fixes the field work in its stated class. The
[eleven-home check](test_clock_split.py) uses the
[portable chart](../row_27/rail_match.md) to recover all 98 work values.
At each of the 1,320 placements, divergence still equals charge after
one free field write and again after booking BC. Include **all** incident
links. The free electric increment and [extra circulation](../row_26/rail_flux.md)
have zero divergence. Booking changes divergence and charge equally.

Thus the same identity holds for any clock profile on the eleven homes
extended by zero outside. Its linear cut term is local, unchanged by
reorienting a link or by staggered reversal (which fixes E), and zero
at uniform exposure. It is a possible **extra detector response** to
unequal exposures. It changes nothing in the calibrated free quadratic.
Requiring the field response itself to remain purely quadratic for
every unequal exposure would exclude this linear term. The uniform
work comparison does not impose that requirement.

One needs an independent restriction on the linear cut coupling or a
separate physical standard for a charged label. Binding contributions,
absolute rest units and transfer from an exposure to free motion are open.

Replay from RER with `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_15.clock_split`.
