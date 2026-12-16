# Can B time a field interval with a colour exchange?

**2a · B can calibrate a material standard on BK.** If it runs freely at
the same rate across a field interval, a colour change probability near
one half on the short branch excludes the zero-missing-work fit of the
[three-return AB comparison](../row_26/q_cross_cost.md). The cross-clock
exposure is still required. [Checks](test_q_bk_clock.py)

Use fresh copies of the [sharp AD handoff](../row_26/q_release.md)
on Level 202 r3000, release `20261203-electric-seams-v1`, seed 2026120202,
shot 0, manifest SHA-256
`4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`.
B (1597177784) has neighbours A, C and K (1597177787). K is the only one
outside ABCD. On AD, B and K each have charge +1 in thirds. BC is also
equal-charge. Prepare colour 2 at K instead of 1 on clock copies, leaving
B at 1. BK reads −2, the other outward sums at B and K are 3 and −1.
Keep the other contacts parked. AB and BK cannot share a material layer.

## A local phase sign

For a [registered isolated visit](../../SPEC.md#the-local-comparison)
the two orders have the same electric price. Stripping a common phase,
an exchange angle θ gives cos θ |12⟩ + i sin θ |21⟩. B asks for colour 2
at the stop, or on fresh copies lets one extra ordinary BK visit act
without an intervening measurement and then asks. For g=π/4,

    p = sin²θ,      2p_extra − 1 = sin 2θ.

One standard visit gives (p,p_extra)=(1/2,1). Complex conjugation of
the input to the extra visit gives (1/2,0). Erasing the coherence by
recording the first colour gives p_extra=1/2. The full exchange odd rate
alone stays 1/2. Identical colours give no tick. On BD or BC, B is a
lower and a swap changes BK flux by +4, so this independent clock
argument fails even at equal squared prices.

## The additional comparison

Start the colour standard at B's field launch and end its exposure at
B's first continuing field record. Use separate phase controls as in
[the AB pulse trial](../row_26/q_action.md). For phase σ/6 with
σ=−1,0,1 the first field means at Q (7412→7456, short addresses) and
BK are −σ/2 and −1−σ. The colour permutation carries no electric shift
and commutes with the pulse and with a colour-blind field map. Check
the field returns with the clock on and off. A term E_BK²/108 common
to both colours at a frozen visit need not be harmless to an evolving
field. Require unchanged field evolution and a factorized colour turn,
with coherent parking before any extra visit. Pulse means alone cannot
authorize a sharp material restart. The test checks the material rule
at launch and at the sharp unpulsed first BK value −1 separately.

Let θ_m and θ_f be the accumulated angles over a standard BK visit and
over the field interval. On a separately established first branch
0 < θ_m, θ_f < π/2, with Ω the respective mean exchange rates,

    λ = T_field/T_AB = asin √p_f / (ρ asin √p_m),
    ρ = (Ω_f/Ω_m)(T_AB/T_BK).

For ρ=1 and θ_m=π/4 the positive oscillator fit with the AB vector and
price assumptions and no missing mixed work requires λ≥1.14975064,
hence p_f≥.61653224 using the unrounded bound. With the stated AB
design errors λ>1.136 requires p_f>.60600355. Conversely if both
probabilities lie in [.499,.501] and ρ≥.99 then λ<1.01268. These are
conditional resolution targets.

The sign distinguishes λ=1 from 3 at ideal transfer. Even both readings
agree at λ=1 and 5, since an extra π changes only a global phase.
Unknown ρ can also absorb λ exactly. The supplied v4 visits fix an angle
per comparison. Scheduling one such visit per field write would return
one half by construction. Independent rate transfer, an alias bound and
actual running across the appointments remain open. No elapsed time,
lapse or gravitational response follows from the visit count alone.

## Can B certify a proposed halfway stop?

For the [AB half-interval test](../row_26/q_lift.md) B would need a
repeatable **interior event** shared with the field detector. On fresh
copies stop the clock at entry, that event or exit. At each form

    z = (1−2p) + i(2p_extra−1).

Suppose the hand runs uniformly in the time used by the field fit.
At fraction x of the write, z(x)=C exp(2iΘx), allowing one common
nonzero complex gain C. Then z(x)²=z(0)z(1) iff Θ(2x−1) is a multiple
of π. Thus for an independently bounded 0<Θ<π the test selects exactly
x=1/2 without knowing the gain or rate. At Θ=9π/4 the fractions
1/18, 1/2 and 17/18 all give the same three full readings as Θ=π/4
at half. A variable rate could also bisect the angle at a different time.

For example assume π/4≤Θ≤π/2 and |C|≥.9. Errors ≤.0003 in each
probability move each argument by at most α=asin(2√2·.0003/.9).
If the measured ratio z(x)²/[z(0)z(1)] has argument within .001
radian of zero, then |x−1/2|≤(.001+4α)/π<.00152. The true unwrapped
defect lies in [−π,π] here. For the two oscillator predictions with
cost B≤12, |K′|≤B by differentiating the sine responses. Timing then
costs <.01824 per prediction, leaving room for .005 error in K across
the gap 4.95711−4.90871 with the other inputs fixed. The two-shear
answer at x is at most 9x, still below 4.514. Error .0008 per signed
AB mean costs .0048 in K. The two closest intervals still have
more than .0023 between them. The shutter must stop at a common
fraction for both pulse signs or sample the same timing distribution
within this bound on both signs. Otherwise the background can survive
the subtraction.

These are design requirements. The [record schedule](../../../reciprocal_seam/CLOCKS.md)
supplies no such subrecord. Even the [junction of the two shears](../row_26/q_strokes.md)
can occur at any duration fraction with identical complete records.
