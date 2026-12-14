# What sign would a shared source need on each side of a boundary?

**A positive addition to the slowest field mode fails a three-region test
for a nonnegative source.** Even the largest allowed entropy response of
the middle region falls short by over .0006 nats per unit of added
occupation. With an independent assignment of the ordinary energy the
proposed *cumulative* excess must even change sign. This tests one
identification of a source on a small chart. It measures no galactic
force.

[Readings](cap_profile.json) · [Rational bounds](cap_profile.py) ·
[Checks](test_cap_profile.py) · [Field experiment](../row_26/smooth_cap.md) ·
[Conditional kernel and finite proof](../row_26/shell.md)

## A comparison without a prescribed profile

Use the [three nested readings](../row_26/smooth_cap.json) on the Level 3
v4 chart about face 40 near the 84–87 link. Release
`20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256
`3d219cfc680b34b9ac5a66d3b6e870b5d0a23f1e7370322791dee0dac3801135`.
The chart and registers are those of the [cap experiment](../row_26/cap_mix.md).
On fresh copies add equal independent Gaussian variance t to the two
whitened quadratures of the lowest nonuniform mode of the free c5 vacuum.
This perturbation is stationary and its total quadratic energy slope
is +.325135. No matter is released. The preparation and the identification
of the first three mode directions with a survey sky are supplied.
The archived contact does not include these subsequent readings.

The observers compare face potential differences and centred fluxes, with
the total flux retained. Use the **right** entropy derivative at t=0 in
nats, checked from [independent entropy differences](../row_26/test_smooth_cap.py).
As a control subtract the entropy slope of the central total-flux answer,
retaining the average conditional entropy. Allow .00001 absolute error
on each final slope separately. A subtraction must fit that same budget.

| Faces | Survey radius allowed, radians | Full | Conditional |
|---|---|---:|---:|
| 3 | .156459 to .200073 | .00059840 | .00048550 |
| 5 | .207213 to .256868 | .01212851 | .01207505 |
| 8 | .278274 to .308438 | .01345682 | .01339427 |

These outward-rounded windows permit every radius consistent with the
same face memberships on this chart. They are independent of the entropy
fit. Let S(a) be a slope and set x=1−cos a, Y=S(a) sin a. Test the
[spherical response](../row_26/shell.md#conditional-observer-experiment)

    Y(x) = K ∫ max(x−u,0) dM(u),       K > 0.

Here u=1−cos θ, with θ measured from the same centre. This allows an
arbitrary finite radial measure, including contributions outside the survey.
It assumes a common gain and a common perturbation across the three regions.
The secant on any interval is the average of K M([0,x]) over that interval,
by integrating the kernel in x. For a nonnegative measure successive
secants must increase or stay constant.

The first and last readings alone then require the middle slope to be
below **.01151** for the full reading and **.01145** for the conditional
one. Both fail. This is a retrospective check on one measurement using
the other two. No choice of a common positive gain changes the comparison.

## Why tuning the radii cannot help

For two radii a<b and positive slopes p<q, the secant is

    L(a,b) = (q sin b − p sin a)/(cos a − cos b).

Its derivative in b is negative. The derivative in a is positive if
q/p > (r+1/r)/2 for r=tan(b/2)/tan(a/2). Differentiate to get the ratio
(1−cos a cos b)/(sin a sin b) on the right. The reader checks the inequality
even with the worst slope errors and r bounded by b/[a(1−b²/8)].
Thus for both successive secants the most favourable radii are the
smallest first radius, largest middle and smallest last. Increase the
two end slopes by their errors and decrease the middle by its error.
Rational sine and cosine bounds give

    first secant > .1448,     second secant < .1097.

Repeating with the proposed middle limits above in place of the measured
middle value still gives the wrong order. Raising that value only increases
the discrepancy. For a signed source, negative weight times K within the
two intervening shells must therefore exceed .0351 in magnitude. The
second secant minus the first weights each such contribution by a
nonnegative factor at most one, and vanishes outside those shells.

## Even a cumulative excess can fail

For this further test take the ordinary source to be the positive
[kinetic and shared potential prices](../row_26/smooth_cap.md#a-specific-local-price)
on the faces. Use the same gain on the total and ordinary sources.
At the five-face boundary the ordinary sum is .004803153. With absolute
error .000001 per face and **any K from 25 to 28** (diagnostic value
26.648), the scaled ordinary sum lies between .11995 and .13463.
One needs only this calibration and nondecreasing cumulative ordinary
price, without specifying its shape on either side.

* On the inner interval the scaled ordinary cumulative price is at most
  .13463. The mean scaled **excess** is therefore greater than +.010.
* On the outer interval the ordinary contribution is at least .11995.
  The mean scaled excess is less than −.010.

This excludes positive excess everywhere even allowing signed changes of
local density. It uses the full and conditional readings separately.
The sign of a static gravitational response additionally needs the
[active source including pressure and support](../row_26/volume_mass.md#physical-meaning-of-the-flux).
No such identification follows from the face prices.

**Control.** On the same regions use the measured equal additions to the
three modes at radii .1573, .232 and .2789. Starting from zero
the three secants are .03318, .15483 and .17325. Placing their successive
increments at zero and the first two kernel boundaries gives a nonnegative
scaled measure reproducing all three readings exactly. This is a witness
of compatibility, not a derived profile. The [tests](test_cap_profile.py)
also reconstruct the slowest-mode readings with a negative increment.

The next physical comparison requires a surveyed common region, independent
ordinary and overlap source calibrations, and a prediction of motion and
light at the ordinary gravitational coupling. A failure on these field
copies leaves that chain open.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_19
python -B -m "$p.cap_profile"
python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$p.test_cap_profile"
~~~
