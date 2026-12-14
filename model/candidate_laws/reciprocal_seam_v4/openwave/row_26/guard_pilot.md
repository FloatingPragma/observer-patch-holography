# Can two outside receivers read the entropy slope electrically?

**Yes, at the six-owner reference.** A fresh strict birth supplies the probe weights. Two receivers recover the changing completion score without resolving colour or counting the openings on the trial. A separate exit test shows why a material tag needs an independent spatial calibration before it measures proper area.

[Replay](guard_pilot.py) · [Results](guard_pilot.json) · [Tests](test_guard_pilot.py) · [Six-owner stationarity and manifests](code_stationarity.md) · [Original full cut](../../../reciprocal_seam/openwave/row_26/rim_capacity/full-cut.json)

## 2a · A booked comparison with one binary result

Use the same two Level 202 cuts, twelve openings, uniform conditional refinements and native primary operations as in the linked six-owner calculation. The replay checks the release manifest identities against the archived [crossing survey](../../../reciprocal_seam/openwave/row_26/rim_capacity/crossings.json) and full cut. This is a simulated follow-up on the [booked protocol retained by v4](../../SPEC.md#what-stays-fixed). The detector uses a separate supplied preparation. No double is put into free v4 motion.

At each guard on fresh copies perform the following comparison.

1. Prepare a strict double-vacancy birth on a separate blank pair. Use one weak output as the receiving pilot, summing over both collar outcomes and retaining either pilot charge. The [native columns](../../../reciprocal_seam/electric.py) give charges 0 and −3 with probability 1/2 each, in thirds, in both orientations. Supply independent pilots with that distribution at receivers 1597173359 and 1597173373. Preparing these probes and blank test links is part of the apparatus.
2. Book the full exchange between the receiver and its guard, 1597173357 and 1597173370 respectively. Record the signed link change ΔE, with the two ends reporting opposite signs. An inverse exchange restores each sharp input and pointer. A recorded branch can still have lost coherence. No later observation depends on that branch.
3. Each receiver can keep only the binary answer |ΔE| = 4. Call the sum of their two hit probabilities B. Alternatively add the mean squared link changes to obtain Q. Use original trials as the denominator.

For guard charge q the squared reading averages to [q²+(q+3)²]/2. This equals 9/2 for either extreme load. Only a colour single with q=1 can give a hit and only against the −3 pilot. A uniform single therefore gives a hit with probability 3/10 and mean square 69/10. For an opening with j single guards and d = 5ʲ outside completions,

    B = 3j/10,        Q = 9 + 12j/5,        Q−9 = 8B.

The three other exposed owners carry weak outputs at this cut. Counting one receiver per exposed owner adds 27/2 to Q and zero to B. The [full boundary count](../../../reciprocal_seam/openwave/row_26/rim_capacity/README.md#read-every-exposed-stock-on-the-six-owner-cut) adds ln 4 to ln d. Both offsets cancel. Counting every port separately gives the private guard twice the weight of the shared guard and fails on openings with equal d. With a fixed neutral pilot the two extreme stocks alone would read 0 and 9 in squared units. The paired preparation removes that asymmetry.

## What has been discharged

Let P be the independently calibrated [sum of six odd probabilities](code_stationarity.md). At the native reference, for every normalized direction in opening probabilities, H is the interior opening entropy and

    δH = (10 ln 5/3) δP = −(10 ln 5/3) δB = −(5 ln 5/12) δQ.

This identifies the record entropy derivative on the declared family using three material readings. At finite changes the last two expressions with opposite sign give the exact change of the mean log completion count. The finite change in H additionally includes the relative-entropy correction.

| Agreement | Q | B | Exit fraction conditioned on a hit |
|---|---:|---:|---:|
| Ordinary 6/11 | 145/11 | 23/44 | 34/69 |
| Held 25/44 | 1449/110 | 459/880 | 679/1377 |

Thus ΔB = −1/880, ΔQ = −1/110 and the predicted completion contrast is −ln(5)/264. On each trial a receiver is comparing a material current with a reference. Q is a squared **change**. On a blank test link it also equals the change of squared flux. An inverse swap returns that quantity to zero. It supplies no conserved stress tensor or independent energy in proper-time units.

## 2b · Reduce the area test to one ordinary calibration

On normalized opening variations let V and A now denote independent first variations of proper volume and area. [Ordinary calibration in Lean](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/StationarityReadout.lean#L84-L99) reduces the remaining stationarity premise to two checks.

* At fixed proper volume, every variation leaving B unchanged must leave A unchanged. This is the inclusion ker V ∩ ker δB ⊆ ker A. Charge or colour data alone cannot establish this inclusion.
* Use one independently calibrated ordinary transfer u with V(u) = 0 and nonzero area and hit contrast. Require η A(u) = (10 ln 5/3) δB(u), with the same positive η as for ordinary material.

Indeed subtracting u times δB(x)/δB(u) from any fixed-volume change x leaves a zero-hit change. The inclusion makes its area response zero. This proves the required equality on all such x, without directly resolving a weak gravitational signal. If η is calibrated here, the remaining transfers must be predictions.

**Controls on candidate spatial readers.** The [original survey](../../../reciprocal_seam/openwave/row_26/rim_capacity/crossings.py#L213-L244) checks all 17 one-step and 31 two-step endpoint pairs across the twelve openings. The first arrival versions and slots are unchanged. For any fixed area and volume rule using only those unchanged entries the residual ln d − ηA − λV − constant has maximum absolute value at least ln 5, since the completion log ranges from zero to 2 ln 5. Such a rule cannot supply a nonzero calibration.

A second candidate samples the two guards uniformly, retains a hit and then samples one of that guard's three ports uniformly. This is a conditional statistic on the recorded opening and enrolment, with separate copies for material and path comparisons. The shared guard has one exterior port, the private guard two. The held preparation reduces the shared hit rate while preserving the private rate. As the table shows, the conditional exit fraction increases when the required area score decreases. At matched volume this excludes using the exit fraction with a fixed positive scale. The sample changes with the preparation. The [proper-displacement comparison](../../../reciprocal_seam/openwave/row_26/rim_capacity/README.md#measure-the-rim-independently-by-counting-exits) requires spatially uniform starts at calibrated density and isotropic directions or a proved equivalent. Neither rule above establishes that sampling law.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$p.guard_pilot"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_guard_pilot" "$p.test_guard_signs"
~~~
