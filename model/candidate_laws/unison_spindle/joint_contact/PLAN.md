# Can receivers count missed turns with the first port?

This is a test of a separate Spindle construction. Run
unchanged Unison Spindle and Unison Loom at the same
bookings. The final law remains open.

## 1 · What changes?

During every active repair let the free turn and the first
local port act in one exponential. Use the same signed
opening contrast, first port and hand generator. Keep
the other comparisons, all links, carries, reads, resets,
delivery and sealing. Add no pulse, register or detector.
All three arms must reproduce the same repair and field
files. Run each to consent and replay each byte for byte
with the [Collider](https://github.com/muellerberndt/large-defect-collider/tree/5e1371f8276a9b01989c3dbc855c178da660f31d).

Use [48 Level 1 and 96 Level 2 bookings](panel.py) with
streams 640 for the joint operation, 638 for Spindle
and 637 for Loom. Earlier settings helped choose the
sample size. The code check on L2-5010093 is outside
this sample. Test survivors of the calibration on
separate spheres. A disagreement of the shared records
or a failed settlement invalidates the run.

## 2a · Which angles are admissible?

Receivers 0 and 79 on Level 1 and 0 and 319 on Level 2
compare all delivered active records. Keep signs through
report 47 from zero or the last active report, whichever
comes first. Use a hand prepared or reset immediately
before this report. Include every such sign. Test the
levels separately. Repeat on the Level 2 subset moving
to a different home with the same vacancy or double at
the start and finish. This last filter concerns loads
and makes no assumption about particle identity.

Use the [previously learned](../registration/learned.json)
Spindle pair under `constant` as the fixed forecast for the
joint operation. The same file provides the separate
Spindle and Loom forecasts for their controls. No angle
fit to the test sample supplies a forecast.

In each sample and arm test both orders of a separate
turn and first pulse, allowing two free common phases.
For the joint operation allow any common real triplet
angle and any common doublet phase, with no frequency
ratio imposed. Compare the observed signs with each of
these families by the following rule.

* Project the joint forecast off the affine span of the
  competing probabilities. Use the normalized residual
  as a direction for a one-sided test of excess positives
  in that direction. Weights depend on settings alone.
  Include the residual projection of the competing family
  in the upper bound.
* Beyond 64 radians in either direction use the limiting
  block diagonal drive with arbitrary phases. Bound the
  error by the commutator estimate
  $|z|\sqrt{0.24}(2+|z|)/64$ per noncommuting sign,
  where $z$ is the signed port angle. No rate cutoff.
* Cover the intervening range by intervals of width
  1/2 radian. Use the direction from the middle and
  maximize over the doublet phase at each endpoint.
  Allow squared interval width divided by eight for
  linear interpolation of each probability. Bisect
  surviving intervals through width 1/64.
* Check the frozen probability forecast for each arm
  along the constant direction, its difference from
  a stopped hand and the joint versus separated Spindle
  contrast. Use two-sided tests here.

Assume independent hand draws conditional on the settings.
Allow $10^{-7}$ per probability for numerical error and
check by independent propagation. Use Hoeffding bounds at
risk $10^{-5}$ per test. For a true angle at most one
interval per depth is needed to retain it. Assign shared
endpoints consistently. Even with six depths, both orders,
the far region and three forecast directions in each of
nine comparisons, the total risk is at most 0.00108.
Preserve all ties. Require the Level 2 joint data to retain
the learned pair on the forecast checks and the learned
triplet angle in the cover, exclude both separated orders
and exclude every triplet angle outside $(0,2\pi)$.
Report the other samples even if they fail this criterion.

## 2b · What could follow?

A finite bound would remove arbitrarily fast rotations
in this instrument class. It would leave a physical
conversion open. A fitted interval for the joint operation
cannot be transferred to ordinary Spindle. A clock usable
for ranging would need a calibration between observers
and a tested relation to the measured signal returns.
