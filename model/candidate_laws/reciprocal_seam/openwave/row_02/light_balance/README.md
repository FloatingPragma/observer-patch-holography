# Can a change in light energy weigh the negative single?

**Light measures a cost of delivery.** Two changes of frequency predict a third comparison, **1/28** of a field energy unit, on the same Level 202 contacts. The direct calculation at that third contact agrees. Sending the original double gives the same light readings. On some trials the outgoing light gains energy while the charge also ends at a higher electric energy. A balance using just an incident quantum and a recoiling particle misses the work supplied by the apparatus. **OW-02 stays Open.**

[Which charge can the observers weigh?](support/PHASE.md) A comparison with the original partner neutral isolates a stationary electric difference on five apertures. The reference removes three positive suppliers as well as the negative single. [Can the local clocks separate the charge?](clock/README.md) A second light mode changes their readings and leaves the charge phase unchanged.

[Question and controls](DESIGN.md) · [Data](light.json) · [Detector calculation](measure.py) · [Collider replay](check.mjs) · [Independent oscillator calculation](test_light_balance.py) · [Finite implications](LightBalance.lean)

## The observers and the calibration

On [footprint 79044661257994](../catalogue_balance/README.md) use the negative single at A (1553752664), its neutral partner H (1553752688), and two empty receivers B (1553752667) and C (1553752665). The archive gives the sharp charges, the A–H birth and the booked A–B exchange and return. At the three hexagons touching A, 13 owners report charges summing to zero. A and 1553752999 each read −3 thirds of e. Six report +1 each. The remaining five read zero. All 15 contacts are reciprocally enrolled.

**Supplied on fresh copies.** Keep these three complete hexagons as a finite field apparatus. The outer faces are omitted, including the second face touching B–C. Use the [declared field step, action, vacuum covariance and record clocks](../../../SPEC.md#declared-construction). Hold all other stocks and the original partner fixed. Supply the static electric gradient for each initial placement with no initial magnetic mean. Preparing the charge at B includes resetting the field to that gradient. The archive contains neither this reset nor any of the quantum counts below. The light inputs and the collective detectors resolving the modes of these 15 links are supplied.

Give the charge two opportunities to move, separated by one continuing record of each participant under c3 and c6. Use the [balanced pulse](../dressed_charge/ECHO.md#a-charge-reading-that-cancels-a-static-bias) (I − iS)/√2 where S is a full exchange including its flux. To exchange A and C, swap A–B, pulse B–C, then swap A–B again, parking the field during the word. With a vacancy at B the extra exchange of two empty stocks writes zero. On arrival the charge either moved at the first opportunity or waited for the second. Keep the same swap phases in the two pulses. A separate copy records which opportunity moved it.

## What is counted

Launch exactly one field quantum on the higher line and count arrivals of the charge together with **exactly one** quantum on the lower line, all other modes empty. Reverse the light settings on a new copy with the same material start. No division by the number of arrivals enters the joint rates. These are calculated probabilities per million preparations of the selected charge. The marked column applies in both directions when the order is recorded.

| Route | High to low | Low to high | Marked | Energy difference inferred from the two settings |
|---|---:|---:|---:|---:|
| A to C | 710.429 | 698.123 | 357.476 | 25/112 |
| B to C | 107.677 | 106.108 | 54.235 | 3/16 |
| A to B | 0 | 0 | 0 | Unresolved with these light settings |

Reversing the material delivery interchanges the first two columns. The [ordinary quiet contact](../radiation_balance/README.md) of a settled single has no such transfer. In the present stationary preparation with the pulses off, each input is an eigenmode of the free step, so it remains on its own line.

**Predict A to B.** Subtracting the two resolved costs gives 25/112 − 3/16 = 1/28. The low line does not couple to A–B. Use the field vacuum and the high line there instead. With no incident quantum the joint probability of arrival and no outgoing quantum is 0.97033370, against 0.48518404 when marked. Their ratio agrees with 1 + cos(1/84). For a signed check, use one high quantum to vacuum and the reverse. The joint probabilities 0.02364984 and 0.02337480, against 0.01459425 when marked, recover +0.03571429. The static answers were known at design time. Both readouts use the same simulation. A separate mass measurement remains open.

## How to reproduce the inference

In thirds of e, let D take outward sums and M contain the three oriented face boundaries. Solve D E = q and MᵀE = 0 for each position of the negative unit. The three static values EᵀE/36 are 355/1008, 391/1008 and 145/252 at A, B and C. The pulse calculation uses the product of the 15 seam factors exp(−i E²/108) at each position. Cross terms with radiative displacements vanish by MᵀE = 0.

MᵀM has diagonal 6 and other entries −1. The all-equal face direction has eigenvalue 4. Its orthogonal plane has eigenvalue 7. For a displacement w in the electric links, set p = Mᵀw. The squared projections are (Σp)²/12 and (pᵀp − (Σp)²/3)/7. Use the high direction parallel to the projected transfer on each route, including the reverse, with its orthogonal partner empty. A–C and B–C have different high directions. In route order AB, AC, BC the squared projections are (0, 18/7), (3/4, 6) and (3/4, 6/7). The elementary controls check the full sharp shifts, one update and the residual after return in the Collider kernel.

The per-record phase angle is θ = arccos(1 − λ/18). The conserved quadratic has spacing Ω = 3 sin θ on the [declared oscillator calibration](../dressed_charge/PATH_CLOCK.md#full-field-calculation). Its two spacings are 1.885618 and 2.374634. Keep the phase angle and energy spacing distinct. In each active direction the squared coherent displacement is the squared projection divided by 36Ω. For distinct modes i and j the one-to-one matrix element of a real displacement a is −aᵢaⱼ exp(−‖a‖²/2). A missing quantum on either side removes its corresponding factor. The numerical control also propagates both splitters in oscillator bases with 8 and 12 levels per active direction.

Let d be the higher minus lower angle, using zero for vacuum, and δ the static phase cost of moving early. The common transition amplitude multiplies the early and late components equally. If k is the marked joint rate then

    down = k (1 + cos(δ − d))       up = k (1 + cos(δ + d))
    sin δ = (down − up)/(2k sin d)
    cos δ = (down + up − 2k)/(2k cos d).

Read 3δ on the principal branch. Values separated by 6π in work units alias at one wait. The stated static fields fix a branch for these comparisons. [Lean](LightBalance.lean) checks the signed contrast, subtraction of the two costs, cancellation of a common rest term and the energy inequality below. It does not supply the apparatus or its calibration.

**Resolution.** In each signed check k exceeds 0.00005, sin d exceeds 0.22 and cos d exceeds 0.59. Assuming exact settings and absolute error at most ε on each of the three joint probabilities, the vector with components 2k cos δ and 2k sin δ changes by less than 12ε in norm. At ε = 10⁻⁹ this bounds each work error by 3 arcsin(12ε/0.0001) < 0.000361. This is a sensitivity requirement. No sampling precision is claimed. An additional signed port word at B between pulses shifts the inferred work by π/2 for a single and π for a double, even with the same sharp transfers. This control shows why the pulse calibration matters.

## Which reading is missing?

With a stable target initially at rest and no other source of work, incident energy I and outgoing energy O must obey I = O + K with kinetic energy K ≥ 0. On the upward trials O exceeds I by 0.489016 on the stated calibration. Even the static electric energy rises. The active pulses can supply work. The reverse trials cannot be discarded to infer a [Compton mass](../compton_reference/README.md). These standing modes also supply no independent scattering angle.

The original double at A with a vacancy at H has identical charges at every site to the single with its neutral partner. With ordinary repair held during both experiments, the same complete exchanges give identical light settings and rates. A cost added to the resting charge at every possible location cancels from every comparison here. A direct [balance against the empty receiver](../catalogue_balance/SUPPLIER.md) with the partner retained and the supplier accounted for could discriminate it. The electron, muon, tau and a scalar with these internal readings remain tied.

## Replay

Use release `20261203-electric-seams-v1`, run `level202-r7904`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. The first command verifies the mounted archive and sibling Collider. The tests replay the committed observations without the mount.

~~~sh
python3 -B -m model.candidate_laws.reciprocal_seam.openwave.row_02.light_balance.measure ../large-defect-collider --verify
d=model/candidate_laws/reciprocal_seam/openwave/row_02/light_balance
python3 -B -m pytest -q "$d"
cd Lean
lake env lean -j1 -DwarningAsError=true "../$d/LightBalance.lean"
~~~
