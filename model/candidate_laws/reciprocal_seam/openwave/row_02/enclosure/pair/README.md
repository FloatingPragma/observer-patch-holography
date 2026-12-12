# Two screened centres on one connected apparatus

**The stationary electrical contribution doubles exactly, from 1/12 to 1/6.** With a shared positive neighbour the pair gives 5/24. Separating the two negative singles moves 1/24 into circulation at zero net field work. A double in place of either single gives the identical electrical history. The result prices two locally neutral groups. It leaves the individual rest energy open.

[Readings](readings.json) · [Experiment](measure.py) · [Collider replay](meter.mjs) · [Independent checks](test_pair.py) · [Finite identities](Pair.lean) · [First single and its partner](../star/README.md)

[Four positions of the other negative single](RADIAL.md) isolate the central field contribution without an isolated trial. Six measured voltage differences reduce the mean 67/216 to 1/12. Two possible material prices agree on every total for these ten stocks and differ by 1/3 on the lower alone.

## The observation

Level 202, release 20261203-electric-seams-v1, run level202-r7904, manifest SHA-256 c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac. Use the last four digits after 155377. The loop goes through 7120, 7123, 7122, 7041, 7043 and 7040. Retain 7120–6928–6931, 7122–7134 and 7041–7052. The [checked block](measure.py) supplies all ten endpoints, links and sharp load and charge readings. Observer 7120 has just received the lower outcome of a split. Observer 7122 also has a lower. All sites have single load. Different labels giving the same colour charge are grouped.

Use a fresh stationary gradient with those readings on this one-loop aperture. Compare field means with the same c5 covariance. The archive contains a booking and its inverse at 6928. In the follow-up hold the first exchange forward. Supply three more full exchanges while field propagation is parked. No exchange after the first is attributed to the archive. Compare each prefix on a fresh replica. Peers check opposite signed flux. A loop observer compares one free field record with release, on the [declared c2–c6 schedule](../../../../SPEC.md#declared-construction). Each single placement is quiet under ordinary services.

| Last booked exchange | Total field excess at release | First magnetic mean | Stationary part |
| --- | ---: | ---: | ---: |
| None | 17/72 | 0 | 17/72 |
| 6928 with 6931 | 5/24 | 0 | 5/24 |
| 7041 with 7052 | 17/72 | 0 | 17/72 |
| 7122 with 7041 | 17/72 | −1 | 7/36 |
| 7122 with 7134 | 5/24 | −1 | 1/6 |

The total is the squared electric mean divided by 36 summed over the ten links, with zero initial magnetic mean. For the marked loop direction C the first magnetic mean B is −CᵀE/3. Its six edges give CᵀC = 6. The stationary part is the release total less B²/24. This measures the free circulation independently of where the charges end up. It is a mean contribution with the common ground contribution removed. No emitted photon count is inferred. An error below 1/2 in the magnetic mean distinguishes the two ideal outcomes; the exact work comparison uses exact simulated readings.

## The chain and the minimum

Let n be the number of negative centres, with 3n positive neighbours available and every other site neutral. Measure the outward sum across the cut around all negative centres. It is −3n in thirds. At most 3n links cross. Expand the sum of (E + 1)² on these links in the outward orientation. The [finite identity](Pair.lean) gives

    36 W − 3n = sum of those squares + unused cut slots + squares off the cut.

Thus each centre needs at least 1/12 of static electrical work. Equality requires three outward readings of −1, no other field and no common neighbour, since a sharp positive owner can supply only +1. This lower bound concerns the stationary electrical sector with the specified charges. The one-centre [control](../star/README.md) also obtains a 1/12 matched difference against nonzero spectator fields.

Exhaust the sharp placements with n lowers, 3n colours and all remaining sites upper. Of 840 single placements, three reach 1/12. The next value is 23/216. Of 1,260 pairs, only 7120 with 7041 reaches 1/6. The next is 7/36. This census uses no measured mass. A breadth-first replay of all parked full exchanges whose electrical work never takes the total above the starting 17/72 reaches eight different fields. Four exchanges suffice to reach the minimum and no shorter word within that budget does. The budget and bookings are apparatus choices. The energy minimum does not prove dynamical selection.

## Why the close control costs more

After the first exchange 7120 and 7122 share 7123. Subtracting two ideal three-arm patterns leaves a unit deficit at 7123 and a unit excess at 7043. The two three-link paths between these opposite sites each carry one half. This residual is orthogonal to the two patterns and costs 6 × (1/2)² / 36 = 1/24. After separation the neighbourhoods are disjoint.

Every parked sharp write adds integers. Each starting loop link is half odd in electric thirds. The final two disjoint patterns have integer readings. The residual must be divergence-free, so on this graph it is zero on the four branches and constant around the loop. That constant is an integer plus one half. It costs at least 1/24 by [the integer bound](Pair.lean). The last three exchanges attain the bound. They need 1/36 temporarily and return it. They cannot extract net electrical work by ending in this arrangement under these conditions. On a larger aperture more circulating directions can exist.

## What the anchor would require

One cannot read 511 keV from the archive. Assigning that scale to the field minimum would give a nominal 1,022 keV for two separated groups and 1,277.5 keV for the close control. **Those are conditional conversions, with no electron mass validation.** The groups each include three compensating charges. A separate vacancy probe distinguishes a double by its strict opening, yet substituting the double while holding material service gives all the same field readings. A common price k per load would give each group 4k above an empty apparatus and a double group 5k. Even exact doubling leaves k free. Against neutral uppers of equal load the shift cancels, but the tested operations do not convert those uppers into the required charges.

The [supplier comparison](../../thermal_reference/current/boundary/README.md) tests whether allocating all local link work could isolate one contribution. The [outside clocks](../clocks/README.md) test a different route. Neither gives an independent energy calibration for the negative single.

From RER with the neighbouring Collider and mounted data, run

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_02.enclosure.pair
python3 -B -W error -m "$m.measure" ../large-defect-collider
python3 -B -W error -m pytest -q -p no:cacheprovider --pyargs "$m.test_pair"
~~~

From Lean run `lake env lean -DwarningAsError=true ../model/candidate_laws/reciprocal_seam/openwave/row_02/enclosure/pair/Pair.lean`.
