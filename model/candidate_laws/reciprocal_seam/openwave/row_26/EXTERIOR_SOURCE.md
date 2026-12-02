# What changes outside a switched material source?

**Reciprocal Seam v3, complete 80-observer sphere, seed 2026120113.** Each observer took a turn as the source. Other observers reported the inserted inventory at every distance reached by the journal. Some also reported a different local material transfer. The transfers affected by a single source switched within two enrolled hops of that source.

## The measurement

The two preparations seal either zero or two units at the source. Every other initial load, ballot, enrollment, analyzer, and random draw is held fixed. A second comparison moves the two units between the source and the most distant observer by first recorded arrival, breaking ties by the smallest address. All 80 locations are tested in each design. Each preparation executes the native material kernel and v3 journal propagation through the seal of every observer. The unmodified preparation reproduces the released sphere byte for byte. The following counts describe matched records on one fixed sphere and seed. They include repeated receivers and routes. [Observation deposit](exterior-source-observations.npz) · [Per-source results](exterior-source-probe.json)

| Observation | Single source | Fixed total, distant counter-source |
| --- | ---: | ---: |
| Source–receiver comparisons reporting the changed source preparation | 6,400 / 6,400 | 6,400 / 6,400 |
| Local inventory changes verified from two-ended transfer receipts | 12,800 / 12,800 | 12,800 / 12,800 |
| Added or removed directed transfers with both endpoints outside the switched sources | 12 | 23 |
| Such changes one / two enrolled hops from the nearest switched site | 10 / 2 | 19 / 4 |
| Exterior observers whose settled inventory changed | 55 | 95 |
| Exterior observers whose terminal clock booking changed | 24 | 42 |
| Changed hand quadrature among identically booked and staged exterior comparisons | 0 / 1,093 | 0 / 1,076 |
| Changed independent report among all distinct exterior receiver–origin pairs | 0 / 492,960 | 0 / 480,480 |
| Changed independent report among those passing through the tested center | 0 / 32,900 | 0 / 32,883 |

A transfer contributes one unit when a pair of observers agree they read two and zero and their strict service is accepted. The orientation comes from the two receipt words. For each observer, summing its incoming units and subtracting its outgoing units reproduces its independently recorded settled load minus its preparation. Summing this identity over a region cancels internal seams and gives its net boundary flux. This discharges **local conservation of this measured integer inventory** on the tested preparations. Einstein premise G3 asks for conservation of the independently normalized stress of the material. Identifying this inventory and its flow with an energy and momentum tensor would require further evidence. [Reciprocal receipt reader](exterior_source_probe.py) · [Einstein premises G1–G6](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex)

Writing \(J_{ij}=1\) for a corroborated transfer from observer \(i\) to \(j\), the local comparison and its regional sum are

\[
 n_i^{\rm seal}-n_i^{\rm preparation}=\sum_j(J_{ji}-J_{ij}),\qquad
 \sum_{i\in B}(n_i^{\rm seal}-n_i^{\rm preparation})
  =\sum_{i\in B,\,j\notin B}(J_{ji}-J_{ij}).
\]

The second equality holds for any finite observer set \(B\) because every interior transfer occurs once with each sign. The shell test uses the negative of the rightmost sum for net outward flux.

## One changed service and an independent transit

With source 8 prepared vacant, observers 10 and 11 recorded a transfer from 10 to 11. With source 8 double, observers recorded 8 to 11 and 10 to 13. The displacement of the second service is visible entirely in pairs' own receipts. Independently, observer 55 received origin 12's report at version 12. Its supplier chain, read from origin to destination, was 12–16–0–4–8–11–10–36–74–75–73–53–55 on both preparations. Receiver 55 recorded word 200 both times. Changing the source changed which nearby donors found available partners while this third observer's signal crossed the same seams at the same recorded versions. [Source 8 and its fixed-total control](exterior-source-probe.json)

## Does this transferred material supply the Newtonian field?

For receiver-defined sets of radius at most k enrolled hops, we computed the net outward transfer across their boundaries separately in each preparation. The rule for a strict write takes two and zero to one and one. A participant can take part in at most one strict write during the material settlement, because all subsequent strict writes require a sharp zero or two. This permits the change of partner at 10. It supplies no three successive free positions of that same material carrier from which to measure its acceleration. At the source cut the net outward flux changed in 45 of 80 interventions. It changed on 10 of 80 one-hop cuts, two of 80 two-hop cuts, and zero of 658 nontrivial cuts at three or more enrolled hops. All observers recorded the extra two source units. Of the twelve exterior transfer changes in the single-source comparison, seven add an outward transfer and five remove an inward transfer. These observations exclude this **source-switched, time-integrated sharp-inventory flux** as a nonzero conserved exterior gravitational flux on these cuts. They leave other observables and propagation scales open. [Shell counts and contrasts](exterior-source-probe.json)

The finite shell theorem gives a quantitative way to identify the required new measurement. Given a radial strength with a nonzero source normalization on every proper shell, its product with shell area obeys

\[
F(r)\,4\pi r^2=q,\qquad F(r)=\frac{q}{4\pi r^2}.
\]

For ordinary attractive acceleration, the sign is inward and the normalization is fixed by the source mass and Newton coupling. The flux calculation tested a concrete candidate for the left side. Calibrated proper radii, an independent freely responding probe or the complete regional Einstein premises, and a coupling connecting the independently measured material to the same response remain necessary to claim row 26. The previously ranged coherent guide uses an additional exchange operation and has a separate instrument calibration. For its selected native source 5, receivers 7 and 64 acquired the changed sharp fact at versions 1 and 7 respectively under both preparations. Neither receiver booked a terminal clock in either arm. These data cannot turn the two guide distances into a gravitational strength measurement. [Lean shell normalization and inverse-square theorem](../../../../../Lean/Geometry/InverseSquareShellLaw.lean) · [Guide preparations and calibration](../../v3/spacetime/radial-acquisition.json) · [Fixed-volume ranging](README.md)

## Can the full boundary readout weigh a relocated source?

On the same 80-observer sphere, move two preparation units from each counter-source to its source. At both ends of every enrolled seam crossing a selected boundary, retain all 48 material bytes per station, including unacquired bookings, hand readings, detector bits and their shared copies. Retain every independent journal entry, plus the time, origin and ingress of the two source announcements. The announced *values* themselves tell the observers which preparation was made. They are separately available as a control. The boundaries are enrolled balls around the source with integer radii from one through two below the recorded distance to the counter-source. Their crossing stations contain neither switch. The radius is in journal versions. [Complete comparisons](closed-surfaces.json) · [Reader and source checks](closed_surfaces.py)

Of the 738 boundaries, 430 give the same joint material distribution under the two preparations on the archived enrollment and detector settings, with at least one such boundary for every source. The stored material readings differ on the other 308. Across all cuts the signed sharp-transfer contrast differs from zero on 22. For source 0, counter-source 52 and radius three, 13 owners lie inside and 13 boundary stations touch nine crossing seams. Preparation and settlement both put two additional units inside. Every independent boundary record has the same distribution in both arms. Both source values reached every station.

To establish equality in law, fix the table arguments of each responding stock and the two exposures of its hand. For each incoming detector copy and each held-partner bit, identify its originating station, chart, detector setting and stock kind from the reciprocal slots, and reconstruct the copy from that station's readings. The kernel uses the same labelled draws at the same thresholds in the two preparations. Multiple boundary stations reading parts of one draw keep that dependence. The enrollments, named suppliers and first-arrival versions agree across both complete journals. These checks yield the same entire panel for every common choice of terminal outcome draws on each certified cut. The archive uses one fixed seed. The equality extends to the terminal probability law conditional on the specified histories and settings. Changing the native seed can change the enrollment. [Native terminal kernel](../../coupled/coupled_run.cpp)

Suppose each extra inventory unit carries a fixed nonzero active source strength \(g\) and the independently read boundary represents its complete Gauss flux on a common geometry. Moving two units across the boundary requires a flux change of \(2g\). Any common function of identically distributed panels has identically distributed outputs, including equal mean flux for an integrable meter. With equally likely preparations, any classifier of the switch using only these records succeeds with probability one half. This excludes every recalibration of this panel as the complete mass-flux meter for that source assignment. It leaves the active mass of a tagged charged stock, other locally accessible measurements and the proper geometry undetermined.

The [finite decision and flux bounds](../../../../../Lean/Geometry/ReciprocalSeamBoundaryFlux.lean) also apply to unequal panels. Write \(\delta\) for the total variation distance between their joint distributions. A randomized meter can change the probability of any output event between arms by at most \(\delta\). Its equal-prior decision error is at least \((1-\delta)/2\). For any finite meter with real readings, the larger of the two mean absolute errors for flux targets separated by \(2g\) is at least \((1-\delta)|g|\). The common probability weight is \(1-\delta\), and on each common reading the two absolute errors sum to at least \(2|g|\). On each certified boundary this gives an error of at least \(|g|\) in one arm, for any private randomness in the meter.

As a normalization control, assign two directed units along the recorded supplier path from source to counter-source and count their signed crossings. For each cut the interior path incidences cancel and the flux contrast is two. This constructed flow checks the orientation, sink and normalization on the actual links. Native material transfers and the received source announcements provide the separate positive controls above. A calculation can read the announced inventory and assign the normalized flux to it. Inferring gravity from that announcement via a theorem requires the source's independently established relation to stress, geometry and coupling on the same preparations. [Inventory and probability checks](test_closed_surfaces.py)

From the repository root, `python -B -O -m model.candidate_laws.reciprocal_seam.openwave.row_26.closed_surfaces --verify` checks the archive and kernel digests and repeats all fixed-total comparisons. In the compact per-source receipt, bit \(k\) certifies equality on the radius-\(k\) boundary.

## Replay

The result-level replay uses Python 3 and NumPy. Run the following in this directory. It reads the original observer outputs, checks transfer orientations and local conservation, traces each certified supplier chain, and reconstructs every comparison in the JSON receipt.

```sh
python3 exterior_source_probe.py --audit
```

The native regeneration also needs a C++17 compiler and the experiment's existing model dependencies. Run from the repository root. The [published source bundle](https://dovybzrnzxfo1.cloudfront.net/local-replays/joined-law/20261201-coupled-v2/source.tar.gz) contains `producer/tables.bin`. The loader checks its SHA-256 digest `7537d4f64fd7e4e39cc2ed1dc9587b0639efaa67f6c8f4ee206e61fcf82be13a`. Without a table path the script rebuilds the binary locally and applies the same byte-level check.

```sh
python3 -m model.candidate_laws.reciprocal_seam.openwave.row_26.exterior_source_probe --verify --tables /path/to/producer/tables.bin
```

The NPZ holds the full material rows, named first receipts and productive update counts for every intervention, the released baseline, adjacency and reciprocal slots, and the two sensitivity controls. Record counts are exact for these coupled random draws. The two-quadrature material hands are binary detectors and the journal's discrete ingress slot is a coarse direction. A finer physical signal requires a calibrated readout on the same preparations. [Independent clock and transit analysis for row 27](../row_27/README.md)
