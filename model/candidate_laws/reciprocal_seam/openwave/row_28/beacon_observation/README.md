# Seven timed marks from each of three neighbouring beacons

The named Level 202 observer recovered seven distinct turns from each neighbouring source in a passive experiment on its original productive comparisons. With identical clock settings, the emitted-to-received period ratio at the preselected slot-0 beacon was **0.999975**, with simultaneous 99% bounds **[0.999103, 1.000848]**. Seven challenges to that beacon each returned two local comparisons after launch. These are readings of identified, clock-triggered messages on a repeatable direct service. A gravitational redshift requires these clocks to measure the stations’ proper times and the beacon to be stationary in the observer’s reconstructed geometry. [Records for every crest and both endpoint clocks](results.json) · [Physical static-beacon theorem](../../../../../../cosmology/oph_cosmological_vacuum_and_structure_formation.tex#L430)

## What the original release supplies

The central journal through version 3,000 contains 13,113,716 strictly distinct origin addresses. Each supplies one initial sharp reading. There are zero pairs of separate emissions bearing the same source address in that journal. On the four stations around the central receiver, only the preselected beacon had a booked port-zero clock. Its raw and compensated arms had exposures 97 and 181, and its four packed quadrature outcomes had value 4. Both arms served a different neighbour, address offset 1597151107. The central station had no clock booking and received zero terminal comparison copies. The original joint source-to-centre crest period is unmeasured. [Native fields and meanings](../../../coupled/row_schema.json) · [Complete central run](../../../v3/runs/level202-r3000/level202-central.json)

We authenticated the central journal and four material inputs, replayed the four local sharp histories through productive comparison 64, and matched all 5,767 central receipts in origin, load, slot and version. For every transfer used as a carrier, the recipient read a fresh joint fact whose supplier held the same sharp value in its preceding snapshot. On the preselected link the replay verified 3,584 such facts arriving at the centre and 1,799 arriving at the source. The other two registered neighbours replicated the experiment. Station selection used the central native slot order before reading the detector outcomes. [Replay source](measure.py)

## What the added observers measured

Each station receives a fresh copy of v3’s two-mode spatial hand. The added detector applies one native exposure pulse per productive local comparison. Each source releases a mark on the first appointment whose measured, unwrapped port-zero phase has crossed another full turn. Its travelling tag contains the source address and its turn number. The receiver copies the new tags when its existing comparison reads that source’s snapshot. The tags affect neither eligibility nor the underlying sharp receipts. Both stations acquire their hand readings independently in fresh matched detector cohorts. The receipt contains every crest identity, both measured phases, the cited source snapshot, and a co-carried native fact. [Native hand spectrum and calibration](../../../v3/CLOCKS.md) · [Crest detector and transfers](measure.py)

Each beacon marked source comparisons **9, 18, 27, 35, 44, 53, 61**. The central station read the same seven marks at **10, 19, 28, 36, 45, 54, 62**. Its first-to-last measured hand advance spans the same six selected periods as the source. The digitized individual intervals of 8 or 9 comparisons occur at both ends. Issuing an identified central challenge on each central hand turn and reading its immediate service acknowledgment gave 21 of 21 returns after two comparisons. This establishes repeated access to the same stations and constant service delay over the tested launches. The stations’ physical velocities and the free-flight portion of that delay require separate observations.

| Central gateway | Source offset | First-to-last measured period ratio | Simultaneous 99% interval | Same marks, two pulses at each central comparison |
|---|---:|---:|---:|---:|
| 0, preselected | 1597151106 | 0.999975 | [0.999103, 1.000848] | 0.499981 [0.499653, 0.500308] |
| 1 | 1597151119 | 1.000062 | [0.999190, 1.000935] | 0.500024 [0.499697, 0.500351] |
| 2 | 1597151113 | 1.000059 | [0.999187, 1.000932] | 0.500022 [0.499695, 0.500350] |

Doubling just the central clock exposure gives the final column. All 21 signal identities and arrival versions remain matched. Correcting for that known factor of two recovers the common-cadence result. Thus the apparent factor of two is a measured instrument response. The same-cadence, one-hop control predicts unit ratio exactly whenever each mark is read at the next appointment. The receipt tests that prediction with independent click draws and the actual source-specific comparison opportunities. No horizon size or gravitational frequency shift enters the detector.

Click counts are newly simulated binomial statistics of the registered port-zero effects, with 8,388,608 matched preparations per quadrature at each tested version. They represent a repeatable ensemble instrument on these frozen histories. The source and central station have independent draws. The three gateway ratios share the same central panel. A joint 99% Hoeffding bound covers both quadratures of all five hand panels at all 65 versions. The angular allowance per timestamp is 0.008209 radians. Sampling a full turn is unambiguous at all tested versions within the simultaneous bounds. Phase differences use the allowance twice, and interval ratios propagate the numerator and denominator errors separately.

## Consequence for Row 28

The new detector resolves which source emitted which recurring mark and pairs the actual receiving records. The common clock-duty assumption can be changed independently of those records, and each hand's exposure per commit is supplied by the added instrument. For a stationary beacon in a static de Sitter patch with calibrated proper times, the theorem gives \(A_H=A_s/(1-q^2)\). The slot-0 interval includes unity. Even granting the physical premises and an independent nonzero shell area, this interval yields no finite upper bound on the horizon area. On its admissible \(q<1\) portion it would imply only \(A_H/A_s\gtrsim558\) using these simulated counting uncertainties. The uninstrumented journal currently supplies no such quantitative bound. [OPH horizon-area enclosure](../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/ObservedSphere.lean#L228) · [Proper-time premises](../../../v3/CLOCKS.md)

From the RER root, provide the four published radius-3,000 material arrays and run

~~~sh
python3 -B -m model.candidate_laws.reciprocal_seam.openwave.row_28.beacon_observation.measure /path/to/level202/material --verify
~~~
