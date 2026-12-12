# Would a sufficiently weak push weigh the charge?

**Even the response to an infinitesimal push reverses direction on the three-site guide.** The initial slope is 10/31. One third of an exchange exposure later it has fallen to 0.310815789. After three exposures it is −0.165417759. The calculation uses the same Level 202 charge and all launch energies. It tests whether the measured initial inertia describes free motion in the weak limit.

[Receiver probabilities](readings.json) · [Pulse and propagation](weak.py) · [Independent rational check](test_weak.py) · [Preparation](../catalogue_balance/IMPULSE.md)

## What would survive the limit?

If the charge coasts without a force, its velocity after a push stays constant. This also holds for its derivative with respect to the strength of the push at zero, provided the derivative exists. One may use an unknown differentiable conversion between the push and momentum. A constant conversion from guide speed to physical speed also preserves this test. No exact dispersion at finite momentum is assumed.

On a free mass shell with energy increment K, rest energy R and calibrated speed c, the [kinematic implication](../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/RecordMass.lean) uses K(2R + K) = c²p². Near a sharp rest preparation, differentiating twice gives R K″(0) = c² p′(0)², where the primes are in the drive setting. This route requires a calibrated impulse and a free kinetic reading. A [covariant internal-energy response](../../../../../../Lean/Geometry/ProperTimeInternalAction.lean) requires the action and the unit timelike history of that body. A constrained charge can transfer momentum to its support. A comparison of a closed body would need the motion and stress of the support and field as well.

## Use existing finite pulses to read the zero-push slope

Use the [three positions](../catalogue_balance/LINES.md) A, B and C at 1553752664, 1553752667 and 1553752665. The electric release is `20261203-electric-seams-v1`, Level 202 radius 7,904, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. These are calculated probabilities on a replica of footprint 79044661257994. The apparatus supplies the two dressed exchanges at unit gain, the guide, the zero field reference and a parked field step. The dwell T counts exchange exposure. No conversion to proper time is made.

Use the sharp launch at A with the three independent binary waits of the [impulse test](../catalogue_balance/IMPULSE.md). The pre-pulse occupation probability at B and the two odd probabilities give the energy curvature C = (1 + P_B)/2 − P_odd,AB − P_odd,BC. Under the stated drive K = C(1 − cos q) and the initial signed current is C sin q. Thus the predicted initial current slope is C. Hold this prediction fixed for a later reading.

After the drive and a dwell with no further push, compare B occupancy and both dressed exchange quadratures on fresh copies. The sum of the two positive quadrature probabilities less (1 + P_B)/2 is the signed current v. Let X have the guide values −1, 0, 1. The measured phase command acts as exp(iqX). Under this drive law any subsequent fixed readout contains only harmonics 0, 1 and 2 of q, because these are the possible absolute differences of X. The odd part therefore has the form a sin q + b sin 2q. Use the existing signed pulses q = nπ/6 at n = ±2 and ±4. The derivative at zero is exactly

    χ(T) = a + 2b = [3(v₂ − v₋₂) − (v₄ − v₋₄)] / (2√3).

This identifies the local slope of the specified phase family even if the controls allow only these finite settings. The continuation to small q uses the phase law. An arbitrary interpolating function is unconstrained between booked settings. A single signed pair leaves one linear ambiguity for the two harmonics on this pulse menu.

| Added load cost | Predicted from launch | Immediate | T = 1/3 | T = 3 |
|---|---:|---:|---:|---:|
| 0 | 10/31 | 0.322580645 | 0.310815789 | −0.165417759 |
| 8 | 74/1183 | 0.062552832 | −0.035011426 | untested |

An absolute error below 0.0005 in each probability suffices to separate every listed delayed result from its prediction. The predicted slope has error at most 2.5 times the probability error, each current at most 2.5 times, and the reconstructed slope at most 10/√3 times. The smallest discrepancy exceeds 0.0117. This is an instrument requirement. No counting noise was added.

## Why the discrepancy persists

Let H be the specified [guide generator](../catalogue_balance/LINES.md), ρ the launch mixture before the drive, V = i[H,X] and V(T) its Heisenberg evolution. Then χ(T) = tr(V(T) i[X,ρ]). The [independent calculation](test_weak.py) reconstructs ρ from the three conserved moments at A. The first derivative of χ with respect to T vanishes at launch. The second derivative, from −[H,[H,V]], is −53/248 at zero load cost and −36373/9464 at cost eight. Analyticity excludes exact coasting on every positive interval starting at launch. The numerical checks use a rational Taylor sum through order 50. For load cost g the norm of H after removing (1 + 3g/2)I is at most 5/4 + g/2 by row sums. Unitary conjugation preserves the norm, the trace norm of i[X,ρ] is at most two and V has norm at most one. The remainder is bounded by 2[(5/2 + g)T]⁵¹ / 51!, below 10⁻¹⁷ at the tested settings.

Even averaging for a long time cannot recover a nonzero free slope here. The average current operator is [X(T) − X]/T. Its response at zero drive is bounded by 2/T since tr(X i[X,ρ]) = 0. This bound controls the derivative before taking the long-time limit. The fixed three-site comparison constrains this guide and this velocity assignment. Neither the initial curvature nor a change of speed units determines the electron rest energy. A changing aperture or an independently measured centre of energy would require its own comparison.

From the research root, run

~~~sh
python3 -B -m model.candidate_laws.reciprocal_seam.openwave.row_02.limit_anchor.weak
python3 -B -m pytest -q model/candidate_laws/reciprocal_seam/openwave/row_02/limit_anchor
~~~
