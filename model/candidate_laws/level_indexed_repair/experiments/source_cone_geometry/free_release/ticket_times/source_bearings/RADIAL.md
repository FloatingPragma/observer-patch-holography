# How far are the measured distances from one radial line?

Suppose a scientist uses the independently occupied station B as the centre of the survey. The paid flight leaves B for station 2 and later reaches C from 2. Could the three measured distances be ordinary spatial ranges along one outward radius? At 96 grants with the ordinary guide, even independently changing each measured length by as much as **24%** cannot make them fit.

| Survey of B, 2 and C | 24 grants per station | 96 grants per station |
|---|---:|---:|
| Ordinary | 24.7033% | 24.3301% |
| Earlier grant at 115 | 24.7007% | 24.1446% |
| Earlier grant at 23 | 24.7945% | 24.1446% |

Each entry is the smallest allowed fractional error on each length that would let *some* ordering of the three points fit on one minimizing radial segment. On the ordinary 96-grant flight the squared distances B–2, 2–C and B–C were $191/288,191/288,283/288$. At that dose the gaps between the sum of the shorter two lengths and the longest were 0.63745 work-length units on the ordinary flight and 0.63104 on both guide controls. The clock intervals do not enter this comparison. A common change of length unit preserves the discrepancy.

### Why three ranges suffice

Let the measured lengths be $a\le b\le c$. A radial line requires one length to equal the sum of the other two. With true lengths allowed to vary independently by a fraction $e$ in either direction, the first possible equality is $(1-e)(a+b)=(1+e)c$. Hence the exact threshold is $(a+b-c)/(a+b+c)$. The [reader](radial_distances.py) restores the fourth funded station and every reciprocal endpoint used to price these edges. It bounds the threshold with rational intervals for all six surveys. With reference landmark 2 and triangle 30–B–2 the smallest threshold is 24.3700%.

This argument applies on one common spatial or optical slice when the reported ranges are intrinsic shortest distances and the three stations lie along a single minimizing radial half-line. In a spherical patch with spatial line element $d\ell^2+R(\ell)^2 d\Omega^2$, the radial segment attains the lower bound $|\Delta\ell|$ for any path confined to the patch. These geometric hypotheses are more specific than measuring three prices for work.

### Can the path go around a closed universe?

For three stations there is a concrete alternative. For any strict triangle with sides $a=d(B,2)$, $b=d(B,C)$ and $c=d(2,C)$, take a round three-sphere of circumference $a+b+c$ along a great circle. Place 2 and C at signed arc distances $+a$ and $-b$ from B. All three arcs are shorter than half the circumference, so the measured pairwise distances are exact. The shortest arc from 2 to C passes through the antipode of B. This construction explains those three numbers alone. The fourth station gives a way to test it.

Use all six surveyed lengths between **30, B, 2 and C**, each visited by the same payment. Every one of the four triples has three strictly triangular lengths. A circle with shortest-arc distances cannot realize this. Label the four points in circular order. Between the first and third points choose the shorter arc. It contains either the second or fourth point. The distances from its endpoints to that intermediate point sum to the length of the arc. This contradicts strictness for that triple. Even if every price can change independently by 24%, all four triples still remain strict on the ordinary, 115-guide and 23-guide runs, at both doses. The smallest threshold among all 24 triple comparisons is 24.1446%.

Consequently the four stations cannot lie on one geodesic in a common round spatial three-sphere of any radius with the six work lengths as intrinsic distances. The argument also excludes a single straight geodesic in simply connected flat or hyperbolic space, where every ordered triple along a geodesic is additive. The result concerns this one paid signal and this particular dictionary between work and intrinsic ranges. A localized source, a changing range calibration, or propagation through several relays requires its own description.

### Does changing radial curvature rescue a free flight from the measured source?

Start at B’s payout and use only the subsequent flight. Among the eleven stations funded in the original survey, the signal subsequently visits exactly **29, 18 and C**. The side of the source from which the signal approached B is irrelevant. This is a retrospective test on the [earlier signed records](../../ow26_closure/retained_source/shell_balance/wake/reporter/prepaid/exterior/stationary/circuit/held/radar/release_range/README.md).

Suppose B is a regular centre of spherical symmetry and the signal moves freely from B. Rotations about the initial direction leave both its starting event and its tangent fixed. By uniqueness of the geodesic they fix its entire path. At each off-centre event its direction from B therefore belongs to one of the two halves of the same radial axis. Suppose further that the stations retain those angular positions when the observers compare their ranges on one common spherically symmetric slice, and that radial arclength from B gives the intrinsic shortest range on each half. Two of the three stations must be on the same half. Their mutual range must equal the difference of their ranges from B. This statement allows arbitrary radial curvature under those hypotheses.

All three possible pairs fail. With 96 grants on ordinary B3 their triangles with B require at least **24.6123%**, **27.7091%** and **28.0253%** length changes for 29/18, 29/C and 18/C respectively, even permitting the most favourable ordering. Across both doses and all three guides, at least one length would need a change of **24.1499%** or more (rounded). The implication allows the signal to pass through the opposite pole. It needs neither the screen angles nor a calibration of clock ticks. It tests the joint account that these stationary work ranges are intrinsic spatial ranges and that this particular paid signal follows a free source-centred geodesic. Matter or light trajectories, the stations' motion, and the physical distance dictionary need their own measurements.

The [direction test](README.md) asks a different question about local tangents on the tracked flight. The percentages above quantify the tolerance of the common-slice range test. They are not estimated uncertainties of a physical ranging instrument.
