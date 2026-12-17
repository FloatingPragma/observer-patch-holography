# Four terminal means separate both field shears

**2a · One electric receiver recovers its gain and both field factors**
in the [proposed joint visit](../joint_field/ACTION.md). Four sharp
material settings suffice. A fifth checks the prediction. The controlled
matter superpositions in [the AB exposure test](q_exposure.md) are
needed only for the extra exchange reading here.

[Receipt](q_shear.json) · [Replay](q_shear.py) · [Checks](test_q_shear.py)

## Observer comparison

Use the same [four Q closures](../row_26/q_release.md) and DE background,
Level 202 r3000, shot 0, seed 2026120202, release
`20261203-electric-seams-v1`, manifest SHA-256
`4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`.
These are simulated follow-ups. After field record one use either
opposed drive or neither. Keep matter parked through record two.
During the next visit let a multiply the electric generator, b the
magnetic generator, and G be the angle of the joint AB exchange.
Add 1597170000 to the addresses. AB is 7764→7784. Start in its
observed order, with no coherent alternative.

Immediately before that visit apply two oriented electric circulations
in thirds, c around Q (face 12) and −d around face 10. Then apply
exp(−iuE/6) at 7737→7414, directed from M to face 10. This is also
the sole electric receiver. Use fresh copies for all four pairs
c,d = ±1 with u = cd. Record the outgoing electric mean at count
three. The two circulations preserve every divergence. Neither touches
AB. The phase preserves the incident electric distribution and commutes
with the full AB exchange. Thus AB's contribution is the same on each
setting, including the effect of its integrated current. This uses
the prescribed order of the two generators and common input preparation.

## Recover the scales

Let k be the receiver gain, B the unknown common baseline. Under the
declared field bracket and units the means are

    m = B + c C + d D + u P,
    C = k ab/9,     D = k (1 − 13ab/18),     P = −3kb/2.

The reverse face-10 turn raises the receiver by one directly.
Its curls on M and 10 are +1 and −6. With face weights 2 and 1
their induced difference is −(1/2 + 6)/9. Q shares two edges
with M, giving +1/9. The phase shifts Φ/(3A) by −u/2 on M and
+u on 10. Only the magnetic factor carries that shift to the meter.

Average m and its products with c, d and cd to obtain B, C, D and P.
For nonzero gain and magnetic response this gives

    k = D + 13 C/2,     b = −2 P/(3 k),     a = −27 C/(2 P).

The four coefficients are independent. With unrestricted offset,
four scalar means are minimal in this affine experiment. For the
held setting (+,+,−) predict B+C+D−P. An extra .01 cd in the
receiver would fit the original four and miss this prediction by .02.

In order AD, AC, BD, BC the AB jumps J are +4,+4,−4,−4. Count
terminal AB hops with probability p on the sharp copies. On two
more copies use the [translated ±i inputs](q_exposure.md) without
the three controls. Half-difference their terminal means to get R.
With the same gain, G = −JpC/(4R) when pC ≠ 0. The receipt uses
a supplied Gaussian electric width three. The calibrations do not
require that shape.

## Checks and limits

All twelve closure and drive combinations at unit gain and factors
give C = 1/9, D = 5/18, P = −3/2 and G = π/4. On AD without the
opposed drive the held mean is 1.975168. The following controls have
the same C = 1/36 and D = 59/72 at gain one.

| (a,b) | G | P | Sharp hop rate |
|---|---:|---:|---:|
| (½,½) | π/8 | −.750 | .14627748 |
| (1,¼) | π/8 | −.375 | .14577287 |

At unit gain and factors, errors ≤10⁻⁵ per raw mean cost at most
0.000065 in k, 0.00009 in a, 0.00006501 in b and 0.00003 on the
held residual. The [test](test_q_shear.py) checks the exact rational
vertices. Each ratio has a denominator of fixed sign throughout the
box, so each coordinate takes its extrema at endpoints. These are
design tolerances for exact controls.

Doubling the phase alone passes the held test and gives apparent
(a,b) = (½,2). Check the phase separately by the
[order fringe](../row_26/q_strip.md) against the reversed face-10
turn, using the same actuator and the short branch. Doubling the
receiver gain on just the ±i pair halves the inferred G. Repeating
the Q calibration within that pair as in [the original
test](q_exposure.md) avoids transferring gain between preparations.
Sign-dependent detector changes remain an ambiguity.

**2b ·** Common duration scaling at fixed rates predicts equal
fractional scalings of a, b and G. The two controls above distinguish
this prediction while their products ab agree. The comparison supplies
neither a physical duration nor momentum transfer. The
[registered release](../../SPEC.md#the-local-comparison) leaves
simultaneous transverse field and charged motion open. The joint
action, calibrated circulations and phase are supplied. No running
coupling follows from these exposure measurements.

From the repository root run
`python -m pytest -q model/candidate_laws/reciprocal_seam_v4/openwave/row_23/test_q_shear.py`.
