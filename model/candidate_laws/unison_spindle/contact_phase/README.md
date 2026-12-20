# Do the hands measure time between contacts?

**Homes 0 and 319 can locate part of Spindle's turn before the
first contact.** The signs allow the entire turn there. In one
calibration, the two gaps inside a report together account for
at most 4.64% of the turn at a stationary home. A different
hypothesis gives each home its own gaps and makes the two
partners agree on when their meeting took place. It too allows
the reported turn to take place before any meeting.

This is a test of [Unison Spindle](../README.md) with
[Loom](../../unison_loom/README.md) as a control. The final law
remains open. The phase bounds concern the specified clocks.
Neither physical duration nor the range to a relay follows
from the order of its reports.

## 1 · What crosses a contact?

Follow a hand from preparation or reset to the trigger that
gives a sign. With no exchange it sees three pulses. A hand
moving from the sender's first appointment to the recipient's
third sees just one pulse and a carry. The first path crosses
both internal gaps. The second misses both. A crossing in the
opposite direction can visit each internal gap twice. The
[selection](paths.py) depends on the transaction words and
the trigger history. Keep every eligible sign, including minus.

## 2a · Where does the hand turn?

The receivers compare active deliveries of two panels of
768 paired Level 2 settlements each. In the [first test](PLAN.md)
allow independent angles in each encountered gap for the triplet
and one free total angle for the doublet. The table gives outer
intervals for the opening triplet phase in radians, modulo full
turns. Each path class has its own calibration and its own test.

| Sender to recipient | First signs per law | Spindle | Loom |
|---|---:|---:|---:|
| 1 to 3 | 31,052 | 0.245 to 0.712 | −0.344 to 0.246 |
| 1 to 2 | 23,201 | 0.245 to 0.810 | −0.295 to 0.344 |
| 2 to 3 | 20,547 | 0.122 to 0.860 | −0.246 to 0.590 |

**The same gaps at every home.** Now take the [two rates](SCALE_PLAN.md)
from each law and allow arbitrary nonnegative lengths for the
four gaps from preparation through readout. Use the same lengths
at all homes. The stationary total in the slower angular unit
can reach one revolution. These fits also use hands that stay
or cross at equal positions. The three reverse paths have a
separate test. The [later comparison](RELAY_PLAN.md) uses reports
two through 48 or settlement on 48 other paired starts and on
40 starts with identified relay replies.

| Panel | Primary signs | Reverse signs | Spindle internal share | Loom internal share |
|---|---:|---:|---:|---:|
| First reports | 150,377 | 40,686 | 0 to 4.64% | 0 to 13.93% |
| Later, common | 21,144 | 4,909 | 0 to 14.37% | 0 to 26.71% |
| Later, relay | 19,934 | 4,741 | 0 to 15.47% | 0 to 24.74% |

On the first reports Spindle admits a setting with 4.058%
between contacts, to three decimals. The upper bound on the share
**after** the first contact, including the closing gap, is
10.76%. Confining motion to the opening gives 0.5106 to
0.5318 radians. The nominal value is π/6. All six primary
and six reverse comparisons exclude a stopped hand and
an even split of the nominal period over the four gaps.
Moving everything to the closing fails on Spindle and ties
exactly on Loom. See the [losses, counts and intervals](study.json)
and [derivation](METHOD.md).

Use a squared loss allowance of log(1000)/2 above the ordinary
forecast, with numerical margins. The risk of excluding the true
setting under the conditional sign law is at most 0.001 per
specified comparison. These panels had served earlier experiments.
The [next test](SHARED_PLAN.md) fixes its comparisons before
generating new records.

## 2b · Can the two participants give a meeting one time?

Of [47 identified round trips](../contact_echo/RELAY.md), eight
arrive at the second appointment in both directions. Each leg
uses the first two appointments of two intermediate homes. Both
chains of meetings exist in each report. The reply uses the
reverse chain in the next report.

Assume instantaneous shared meetings and a common additive unit.
Let the first and second internal gaps be a and b at every home.
Close the loop of meetings in one report. The intermediate homes
give four first gaps. The two endpoints together give two first
gaps and one extra b per arrival at a third appointment. On the
eight short loops this requires 4a = 2a. On 35 mixed loops it
requires 4a = 2a + b. Hence both gaps vanish. This [identity](Meetings.lean)
needs no equal starting times. Extended contacts or a separate
flight interval change the premise.

**Unequal gaps.** Give each pair of partners a single event.
Normalize the shortest gap to one. Minimize the longest gap
over all times consistent with the orders. On the 40 relay
settlements that minimum ranges from 3 to 6. The 48 common
starts give 35/12 to 8. On the 96 new starts the range is
8/3 to 6. Each optimum has a checked assignment attaining
it and a closed walk excluding every smaller ratio.
For example, L2-5030093 has six steps forward at successive
homes and one step back. The backward step spans all six.

**A fresh forecast.** Use the earliest nonnegative times at
this optimum. Allow the resulting meetings to occupy any
part of a common period, fixing the native total turn.
No hand signs enter the placement rule. Test all placements
on the new paired settlements. Among 180,666 signs per law
at reports one through 48 or settlement, 68,079 start from
preparation or a fresh reset and cross at most once. The
[records](shared.json) retain the excluded count, every path
count, both manifest digests, the numerical checks and the
earlier return cases.

| Placement of all meetings | Spindle excess loss | Loom excess loss |
|---|---:|---:|
| At the end, ordinary predictions | 0 | 0 |
| Throughout the full period | 110.906 | 0 |
| At the start | 218.705 | 0 |
| During the final 11/64 of the period | 3.414 | 0 |

The last row is a passing example chosen after scoring. All
surviving placements start at least 82.51% into the period.
The meetings span **at most 17.49%**, while 17.1875% still
fits. Loom is insensitive to the placement because its only
advance commutes with every pulse and carry, and both hands
cross the same total interval.

The two link calculations exceeded their original tolerance
on L2-5071093 at report 48. Keep this reading. Charging the
largest difference to every forecast increases the loss
allowance by less than 0.037. An independent calculation
following every hand agrees on the selected homes and senders.
The predicted probabilities at four placements agree to within
a billionth.
The [method](METHOD.md) gives the interpolation and numerical
bounds. The [tests](test_contacts.py) also insert known
internal rotations and change the names of all homes.

**A return with the wait removed.** Transfer the same placement
and clock rule to the earlier 47 trips. At report 20 of
L2-4460093 home 144 launches toward 42. The outward and return
legs take 12 and 4 units of the 24-unit meeting span. Their sum
is what remains after subtracting the wait at 42. This is the
largest fraction across the 47 trips. The common placement
then gives an upper limit of 11.66% of a period. The last row
of the table gives 11/96 of a period on this trip. The ordinary
prediction gives zero. Strictly positive spacings arbitrarily
close to zero also pass.

These comparisons supply a common rate and a particular
clock rule at the two stations. Extra rotations can hide
arbitrarily long gaps even with Spindle's two rates, as the
[fast clock construction](METHOD.md#which-fast-clocks-remain-possible)
shows. To infer a range would require a calibrated clock
with an independent bound on missed rotations and a tested
relation between the return and a signal's travel. No
particle identity, rest mass or gravity measurement follows.

## Replay

Start with the three panels in the [surface experiment](../surface_recovery/README.md#replay).
Use the same clean standalone Collider revision and new output
folders. Omit the generation option for an existing fourth panel.
The two result files bind the SHA-256 digests of the manifests.
Every full standalone generation includes a replay of both arms.

~~~sh
p=model.candidate_laws.unison_spindle
python -B -m "$p.contact_echo.individual" temp/relays --workers 4 --cases temp/cases.json --out temp/individual.json
python -B -m "$p.contact_phase.paths" temp/contacts temp/relays temp/first --workers 4
python -B -m "$p.contact_phase.later" temp/shared temp/relays temp/cases.json temp/later --workers 4
python -B -m "$p.contact_phase.study" temp/first temp/later temp/cases.json --out temp/study.json
python -B -m "$p.contact_phase.shared" temp/meetings temp/later temp/cases.json --workers 4 --generate "$LDC" --out temp/meeting-results.json
python -B -m pytest -q -W error -o consider_namespace_packages=true model/candidate_laws/unison_spindle/contact_phase
lean model/candidate_laws/unison_spindle/contact_phase/Meetings.lean
~~~
