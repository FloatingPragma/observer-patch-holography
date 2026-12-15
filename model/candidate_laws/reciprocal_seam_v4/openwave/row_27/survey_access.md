# Which observers can distinguish the source by its surroundings?

**All six source holders read the same face index at every corner.** The closest observers with three different face indices are 403 and 489. A survey that assigns positions from the local face alone cannot separate 291 from 481. This is a limit of a particular instrument. It says nothing about whether the two observers occupy the same physical position.

[Reconstruction and controls](test_survey_access.py) · [Source and run receipt](../row_26/six_radii.md) · [Information comparison](../row_26/rim_information.md) · [Area test](collision_area.md)

## The spatial question

On the [registered v4 release](../../SPEC.md#what-stays-fixed), compare 288–291–290–481–483–480 on Level 4, seed 2026120113, release 20261203-electric-seams-v1, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. Rebuild observer 0's entire enrolled chart, including the exterior. Use a probe that reports a face value in each of the three local corner slots on the same trial. Does it give three directions at one holder? Can moving the probe to another holder resolve a transverse separation?

**A restriction on this probe.** In a spherical chart a bridge has the same face on both sides. Two corner slots at its end therefore coincide. At a vertex of degree at most three with at least two bridges, all slots coincide. Indeed, a remaining edge on a cycle would need a second such edge there. Omitted edges already join their two faces. Following shared bridges propagates the same face index through the interior of the tree. This argument requires bridges in the full enrolled chart. Simply selecting a path inside a larger network does not suffice.

The full chart has 5,113 holders, 6,789 links and 1,678 faces. Deleting each of the 263 bridges disconnects the graph. Of 464 holders incident to a bridge, 201 have two face indices and 263 have only one. No such holder has three. All six source holders have only face 105, including the two leaves. Any instantaneous common list of face readings restricted to their corners has rank one as a measurement map, for every preparation. The other colour and clock records are separate measurements. In particular, the endpoint colour comparison still distinguishes the two preparations.

## Why a more distant receiver alone does not fix the problem

The only enrolled way out of the group is 483–482. At 482 there are two faces, 105 and 155. Three links from 483 the branches through 401 and 494 reach 403 and 489 respectively. Those receivers have distinct third faces, 154 and 159. They distinguish the two branches by link count. They give identical link counts to each of the six holders.

More generally, suppose observers report shortest travel times with fixed positive additive link delays and fixed forwarding delays. Absorb each forwarding cost into its outgoing link, correcting for the endpoint convention. Every path from an inside sender i to an outside receiver a passes 483. Its earliest elapsed time has the form T(i,a) = U(i) + V(a), even with asymmetric links. Hence, for two senders and two outside receivers,

    T(i,a) − T(i,b) − T(j,a) + T(j,b) = 0.

The same cancellation applies to corrected round trips. This identity survives arbitrary additive sender and receiver offsets. Multiple external receivers cannot extract the sender's transverse location by differencing these delays. An uncalibrated clock rate, variable service time or a different channel can spoil the cancellation. No link count has been used as a measured duration.

**Discriminating trial.** On matched copies identify the same emissions from 291 and 481, timestamp replies from 403 and 489, keep all waits, calibrate return delays and clock rates independently, and test the four-term difference on withheld records. Repeat on outside senders 401 and 494 as a path control. The graph calculation only checks that the control can discriminate in the equal-link example. No clock trial is claimed here. For a regional area test, use independent directional records or identify a larger surveyed region with the same source comparison. Test its volume and boundary on records excluded from the calibration. Neither the face index nor the exit identity decides the dimension of the reconstructed spacetime.

## Echo strength supplies a separate test on the source

A second instrument uses the [colour release](../row_26/joint_regions.md) with a fixed exterior. Prepare the three-colour reference with q=1/2 plus or minus (outer minus dephased)/512 as in the [two-region test](collision_area.md). Use fresh copies. The endpoint here is the first scheduled joint detection, so we can ask whether it responds to the source **at the same time** in each arm.

Send colour 2 or a uniform blank at the first visit toward the receiver. Count every visit including waits. At the earliest contact reachable along the line, the receiver tests for colour 2. Retain a zero for a miss. On a hit, leave the detected colour in place through the next visit. Replace it with colour 3 or a uniform blank, then ask for colour 3 at the sender on the first possible return. The registered alternating contacts require n visits each way for n links, plus the one wait. A shorter return cannot carry both responses since a visit uses disjoint pairs. The observation is the joint frequency of a hit and a successful return over **all** trials. Use the double difference between the two launch and two reply settings. Finally subtract this double difference in the negative arm from the positive one.

| Sender and receiver | Scheduled elapsed records | Change in double difference |
|---|---:|---:|
| Any neighbours | 3 | 0 |
| 291 to 481 or 483 to 290 | 5 | 1/65536 |
| 481 to 291 or 290 to 483 | 5 | 7/589824 |
| 291 to 483 | 7 | 53/4718592 |
| 288 to 480 | 11 | 5/4194304 |

The [integer check](test_survey_access.py) propagates only the difference. The shared reference cancels. In the one-marker basis it leaves −1/3072 on each oriented edge of the preparation ring, zero elsewhere. The launch and reply contrasts replace a traced letter by weights (−1,2,−1)/3 and (−1,−1,2)/3 respectively. Each contact acts on a ket and bra by (I+i Swap) and (I−i Swap), dividing by two. The calculation keeps both integer components until the last division. It tests all 30 directions. The largest absolute change is 7/294912, from 290 to 288 and its reflection.

**Resolution.** With absolute error e on each of the eight joint rates, allow 8e on the change. Below 0.0000014 per rate both five-record changes in the table are resolved against zero. At 0.0001 no source difference here is certified by that bound. Distinguishing a return from a blank and detecting the much smaller change between sources are different tests. The scheduled delay gives no independently calibrated change in proper time, transverse length or boundary area.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_27
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_survey_access"
~~~
