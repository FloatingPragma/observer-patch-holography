# A measured chord bearing on the retained B3 source

After observer 20 releases one job, B receives it from 30 and C receives it from 2. On the 96-grant work ruler, B’s incoming **30→B** makes an angle of **74.86481°** with **2→B**. The supplied screen chart gives 114.64537° for those same two incoming directions. The sign of the dot product changes between the two rulers. The port identifications are recorded on both ends in either case. [Original detector and screen chart](../../ow26_closure/retained_source/shell_balance/marker_flights/bearings/detector/README.md)

### Which quantities were paid for?

The [original free-release survey](../../ow26_closure/retained_source/shell_balance/wake/reporter/prepaid/exterior/stationary/circuit/held/radar/release_range/README.md) already included the B-, C- and 30-funded columns **after the release grant was admitted**. It had 2's side of every payment and lacked 7's copy of their shared door. We repeated those three purchases, verified every previously retained word and recorded the missing peer. **Station 2 is the only newly funded survey station.** Its 24- and 96-grant books complete both measured triangles. Each survey subtracts the same signal finishing freely on another copy. Its marginal 2-funded issue counts at 2, B, C and 30 match exactly at launch and at both actual detector arrivals. Equality of the other marginal counts at later cuts follows from their terminal payment totals. [Timing of a work survey](../in_flight/README.md)

At release, the two independently purchased next-job bids at (B,C) are (1,2). On ordinary B3 and the held 115 guide the flight is accepted at B on transfer 7, passes from B to 2 on transfer 8 and arrives at C on transfer 43. The 23 guide gives transfers 5, 6 and 41. In all three cases B sees its third local receipt, station 2 receives B’s payment on its own second receipt, and C sees its first receipt. The signal leaves B once and never returns. C’s final acceptance fills its vacancy; the final bids are (1,1). Reversing the three-grant source gives bids (2,1); the blank gives (2,2). Neither control flight hits either landmark. Their work triangles alone cannot establish the bearing of an arriving signal. The paid routes, prices and work counts reproduce on Level 202 collars of widths 14 and 18.

### Two specified outward reference directions

| B3 preparation | Grants | At B, 30→B relative to 2→B, $\sin^2\theta$ | At C, 2→C relative to B→C, $\sin^2\theta$ |
|---|---:|---:|---:|
| Ordinary | 96 | 8543/9168 · 74.86481° | 481/764 · 52.51018° |
| Held 115 guide | 96 | 8447/9072 · 74.78301° | 16803/26885 · 52.23848° |
| Alternate 23 guide | 96 | 8447/9072 · 74.78301° | 16803/26885 · 52.23848° |
| Ordinary | 24 | 8591/9216 · 74.90521° | 61/96 · 52.85693° |
| Held 115 guide | 24 | 8399/9024 · 74.74161° | 1067/1715 · 52.07067° |
| Alternate 23 guide | 24 | 8399/9024 · 74.74161° | 2087/3312 · 52.54291° |

For the first bearing set $X=d^2(B,30)$, $Y=d^2(B,2)$ and $Z=d^2(30,2)$. The straight-chord angle has $\cos\theta=(X+Y-Z)/(2\sqrt{XY})$. At 96 grants on ordinary B3, $288(X,Y,Z)=(192,191,283)$. For the second bearing substitute $(d^2(C,2),d^2(C,B),d^2(2,B))$, giving numerators (191,283,191). Four times the corresponding two-vector Gram determinants, $4XY-(X+Y-Z)^2$, are $8543/5184$ and $136123/82944$. These lengths determine an acute or obtuse angle. Resolving a left/right azimuth would require an oriented reference.

### What can the two detector readings exclude?

**Use 2 as a candidate centre.** It is a common pilot landmark in the original detector. With straight work chords as incidence directions, the crossing at B has a nonzero transverse sine and the later 2→C crossing is radial. **Use B as a candidate centre instead.** B is independently located by the source bid. On the exterior segment from the B→2 receipt to the 2→C receipt, the first incidence is radial and the second has the nonzero sine measured in the table. The signal never revisits B between the two.

A single free null ray in a regular static spherical reconstruction conserves its impact parameter, proportional at each exterior point to $(r/N)\sin\theta$ with positive finite areal radius $r$ and lapse $N$. The two readings in either test cannot yield one conserved value under the stated chord convention. This exclusion needs no fitted ratio of the two radii or clock factors. It does not establish either landmark as a gravitational symmetry centre, identify a work radius with an areal radius, or measure a gravitational strength.

The zero-transverse test has a wider geometric domain. On any regular spherically symmetric spacetime, each rotational Killing field $K$ gives a conserved scalar $g(K,u)$ along an affinely dated geodesic with tangent $u$: its derivative is zero by the geodesic and Killing equations. These three scalars vanish for a radial tangent. At nonzero orbit radius the rotations span the two angular directions, so a later tangent must also be radial. A radial boost of the local frame preserves this distinction. This implication applies in time-dependent spherical reconstructions as well. It still needs the two observed directions to be true trajectory tangents in such frames.

Chords and trajectory tangents can differ. For example, three strict triangle lengths can also be the shortest arcs between three points on one great circle whose circumference is their perimeter. All three shortest arcs lie on one curve despite a positive Euclidean chord-triangle determinant. An independent tangent or angular measurement would decide whether the paid chord convention describes the physical incidence. [Previously derived spherical optical comparison](../../ow26_closure/retained_source/shell_balance/marker_flights/bearings/README.md)

If the stations are allowed to occupy different great circles, their [six ranges admit either an acute or an obtuse arrival](tangent/README.md) in round three-space. On the full twelve-station panel the [greatest round angle is 94.0664°–94.0668°](range_panel/README.md) for the ordinary 96-grant release.

A [dated comparison at the relay](aperture/README.md) reaches B on its third receipt and distinguishes the two earlier approach directions even when the final two contacts agree.

At four visited stations the six work prices rule out one common great-circle fit even allowing a 24% error on each length. On the part of the flight after B, the surveyed stations 29, 18 and C also fail the radial-axis test for a free flight from B on one common spherically symmetric slice with the work prices as intrinsic ranges. [Four-station distance comparison](RADIAL.md)

Run `python3 -ISB read.py` to check the [survey books](books.json.gz), independent source bids, actual incoming doors and exact determinants. Run `python3 -IB acquire.py` in the simulator environment to reproduce both collars. [Registered comparisons](PLAN.md)
