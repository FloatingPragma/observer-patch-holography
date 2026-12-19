# Which clocks run during a return?

**The two ends need a clock response on some of the same trips.**
Homes 0 and 319 compare the journals of 768 settled Level 2 spheres
per law. On Spindle at least 60 of 3,278 selected trips defeat the
explanation that at least one of the two hands stops during its
marked interval. The bound is 43 when using only signs whose entire
reset interval lies inside the marks. Each bound concerns a population.
It singles out no individual trip.

**Can both readings time the trip?** Moving all marked turns to the
last opening before the sign loses at the two stations separately
on Spindle. A model that defers at least one station on every trip
survives the joint test. In an archived example, two distinct
departures affect the very same arrival. Both clocks could be
perfect and that pair would give different outward durations.

[Design](PANEL.md) · [Derivation and controls](METHOD.md) ·
[Finite implications](ContactEcho.lean) · [Results and manifests](study.json)
· [Reader](study.py) · [Tests](test_contact.py)

**Which event marks the return?** In a [second set of 768
settlements](RELAY.md) a home can already see a loop response
before its first changed transfer. Identifying those cases uses
later comparisons. Choosing the question before the reply gives
a separate prediction for the mean load and electric response.
Both resolve that effect. At three successive contacts a
[single input](RELAY.md#can-a-single-input-identify-a-reply)
can identify individual replies. The period between reports
cancels when subtracting the relay's wait on those routes.

**A later launch can return first.** On [two trips at the same
contacts](CROSSED.md) the two transaction responses arrive in
reverse order. The relay can already identify both launches
on 53 of 64 repeated preparations from its local analogue
readings before either transaction changes.
One corner is shared with a launch home. [Removing all meters
with changed transactions](CROSSED.md#does-the-field-reach-beyond-the-changed-transfers)
leaves the local result unresolved. A pooled response remains
after also excluding the neighbouring homes.

**What if the later transfers agree everywhere?** Two isolated
[pulses](FRONT.md) interact at an unchanged contact. Their
first responses also test straight travel with independent
clock rates. The interaction lets two receivers [match anonymous
measurements](AGREEMENT.md) across independent detector draws.

## 1 · What is a trip?

A local load comparison decides which end gets an extra unit.
Change one such decision in a calculation and follow the two
opposite unit differences. A trip goes from A to B and back
to A. It lasts at least a full close at B, three or more contact
steps away. The other difference avoids both stations. All
stopping decisions agree and both differences cancel within
32 reports. The calculation uses later comparison choices.

On [L2-7093](METHOD.md#two-departures-can-lead-to-the-same-arrival)
the vacancy at 186 depends jointly on two decisions by 124
and 127. Its return to 127 depends on a third decision, at
186 and 257. Both orders of service agree on all eight transfer
lists. Only one list occurs in the settlement.

## 2a · What the receivers can predict

**From the opening alone.** Use the initial loads and appointment
order to forecast population means. Every start reaches the eighth
close. Compare four rival means, changing one contribution at a time.
Strength zero is the rival and one the full prediction. The table
gives intervals at the fourth close.

| Changed contribution | Transaction reading | Electric reading |
|---|---:|---:|
| Remove every return to its origin | [0.753, 1.347] | [−0.215, 2.400] |
| Remove returns that reached a second neighbour | [0.660, 1.480] | [−0.662, 2.949] |
| Remove origins at least three contacts away | [0.944, 1.098] | [0.771, 1.290] |
| Reverse the local appointments | [0.902, 1.133] | [0.559, 1.331] |

Both readers resolve the distant term and the order at all three
cuts. The electric reader resolves the total return at the second
close, [0.062, 1.895]. It leaves the part reaching a second
neighbour tied at every cut. This forecast needs no assumption
of a third spatial dimension. [Forecast and errors](METHOD.md#before-opening-the-later-reports)

**Given the later transfers.** For the electric comparison keep
one choice per start only when reversing it preserves the entire
selection. Of 768 starts, 547 qualify, 187 change selection and
34 have no qualifying trip. The signed electric difference is
resolved at B on reception and A on return. The preceding close
gives no resolved difference. Each reading below counts the
shared Spindle and Loom record once.

| Station | Affected closes | Signed sum in units of its root sum of squares | Preceding control | Gain interval |
|---|---:|---:|---:|---:|
| A | 613 | 6.05 | 0.90 | [0.548, 1.697] |
| B | 610 | 7.25 | −0.76 | [0.658, 1.810] |

**With the hand signs withheld.** Add trips at disjoint stations
inside each sphere. Mark the free turns at A from departure to
return and at B from reception to release. Use the sign at the
actual analyser, wherever the incoming hand ends. At A, 22,937
of 26,888 marked turns reach an active answer within the cut.
At B, 3,175 of 3,689 do. Both intervals have full coverage on
2,480 trips. Both begin and end at resets on 1,107.

Fit no angles here. Predict with the [earlier calibration](../registration/BLIND.md)
on unit-load arrivals. Test a common multiplier of the native turns
inside the marks, separately for each station role and law. Hold
other turns at their native rates. Search [0, 2]. The rate intervals
below are outer bounds rounded outwards. The last column gives the
log likelihood advantage over deferral. The rejection threshold is
log(1250), about 7.13.

| Station | Signs touching the interval | Spindle multiplier | Loom multiplier | Spindle over deferral |
|---|---:|---:|---:|---:|
| A | 5,601 | [0.977, 1.022] | [0.947, 1.039] | 281.36 |
| B | 2,846 | [0.848, 1.147] | [0.856, 1.408] | 17.97 |

On the 547 electric pairs alone the Spindle advantage over deferral
falls to 3.36 at B. Using wholly enclosed signs across all pairs
gives 0.97 there. Both are below threshold. Loom's commuting hand
gives the same native probabilities under deferral. Independent
calculations differ by at most 1.42 × 10⁻⁹ in hand probability and
1.78 × 10⁻¹⁵ in electric score.

**Both stations on the same trip.** Permit a different choice of
which hand stops on each trip. The other hand may have arbitrary
answers under the [conditional independence assumption](PANEL.md#can-the-two-effects-come-from-different-trips).
Use the same test for deferral. Each row gives the number of trips
with signs at both stations and the lower bound on exceptions to the
proposed explanation.

| Explanation | Signs | Trips | Log evidence | Minimum exceptions |
|---|---|---:|---:|---:|
| Spindle, either stops | Touching | 2,605 | 55.68 | 60 |
| Spindle, either stops | Enclosed | 1,282 | 38.97 | 43 |
| Loom, either stops | Touching | 2,605 | 24.31 | 25 |
| Loom, either stops | Enclosed | 1,282 | 12.31 | 7 |
| Spindle, either defers | Touching | 2,605 | 0.73 | 0 |

The [second reader](pair_check.py) starts each fired hand at its
own address, follows local slots to the analyser and checks for
reused signs. It uses direct rotations and enumerates the sign
words independently. All five exception bounds agree.

All statistical bounds use the declared detector law and the
independent draws in the simulation model. The family error
allowance is 0.0472. The numerical likelihood bounds use double
precision. The direct checks concern five rates. They give no
uniform roundoff certificate over the continuous interval.

## 2b · What the common record fixes

A and B can agree on the order and compare the two intervals.
If both clocks share a calibrated unit and the markers time the
contacts, subtracting B's wait from A's interval gives the sum of
the leg durations. Even then a single comparison allows a common
lower travel time of zero. To measure a range the observers need
a signal with a calibrated delay and propagation rule. The
[clock and offset argument](METHOD.md#2b--from-common-events-to-a-travel-bound)
leaves the physical time scale and the dimension open.

## Replay

Use the [standalone Collider environment](../registration/BLIND.md#reproduce)
and clean revision `5e1371f8276a9b01989c3dbc855c178da660f31d`.
The booking at `7d5d1b54a` precedes generation. The readers at
`ae56c4957` and `c15ddc1e0` precede inspection of the fresh outcomes.
The [result](study.json) binds the eight manifest SHA-256 digests
to the four [seed groups](panel.py), the calibration and the
per-start markers. The marker file also gives the home addresses,
contact sequences, omitted starts and coverage counts.

~~~sh
p=model.candidate_laws.unison_spindle.contact_echo
python -B -m "$p.panel" temp/echo "$STANDALONE" --workers 4
python -B -m "$p.study" temp/echo --workers 4 --markers temp/echo/markers.json
python -B -m "$p.pair_check" temp/echo temp/echo/markers.json --workers 4
python -B -m "$p.shared_arrival"
python -B -m pytest -q -o consider_namespace_packages=true model/candidate_laws/unison_spindle/contact_echo
~~~
