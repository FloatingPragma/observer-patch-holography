# Register two colour frames before the visitors interact

**A comparison at their first possible meeting measures the colour overlap on all six launches.** It distinguishes unequal outer steps on 1235 from equal steps on 1544 and 21352. Three other launch settings test the relative colour frame. Two spatial calibrations survive those checks and give different ranges.

[Calculation](colour_registration.py) · [Counts and probabilities](colour_registration.json) · [Path and filter tests](test_colour_registration.py) · [Guide registration](../row_26/probe_guide.py)

## 2a · One terminal measurement on each copy

Use the [six neutral holders](../row_26/crossing_bit.md) at Level 202 r13952, release 20261203-electric-seams-v1, seed 2026120202, manifest SHA-256 da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07. Attach colour singles of charge +1 in thirds at the two enrolled side branches of sites 24 or 35, in that order. Call the two outside holders 7 and 8. Use the registered home names and [priority order](../row_26/probe_priority.json). Prepare zero flux on all seven active contacts with [balanced frozen exterior paths](visitor_balance.md). Keep those paths fixed across colour settings. Count every continuing record including waits from release on each clock. These are simulated follow-ups with matched starts.

Prepare each visitor in the rank-one colour block of its [booked generator](../../charts.py). For 24 use the parent ports facing along 23 and 45. For 35 use those facing back along 32 and 54. On a fresh copy stop at the indicated count, ask whether both members of the indicated pair carry +1, and if so read their joint odd exchange sign. Keep three outcomes, miss, even and odd. The sign analyser is supplied. On a meeting the two charges are equal, so exchanging them leaves the electric reading unchanged. There is no intermediate measurement.

| Entry | Branches | Parent ports | Stop | Meeting sites | Meeting probability m | Joint odd probability o |
|---|---|---|---:|---|---:|---:|
| 1235 | 24 | 8,0 | 3 | 4,8 | .12499720 | .05772413 |
| 1235 | 35 | 10,3 | 2 | 3,4 | .06249907 | .02886228 |
| 1544 | 24 | 10,10 | 3 | 2,3 | .03124977 | 0 |
| 1544 | 35 | 8,8 | 2 | 3,4 | .12499720 | 0 |
| 21352 | 24 | 3,3 | 4 | 3,4 | .03124977 | 0 |
| 21352 | 35 | 0,0 | 3 | 7,3 | .12499720 | 0 |

Enumerate every stay and transfer of a positive charge up to the first possible adjacency. In each case there is just one such history and no prior tag–tag contact. Every seam used by a charge in that history is new. The [release probability](../../SPEC.md#the-local-comparison) against either neutral letter is identical, since both have charge zero. Each successful path acts on the remaining neutral letters by a scalar times a unitary identification. The scalar modulus squared m is the product of the indicated transfer or stay probabilities. The tests check the entire 20-dimensional neutral input space. On arrival the two colours are still in launch order, with their coherence intact. Thus

\[
  \xi=\operatorname{tr}(P_aP_b)=1-2o/m .
\]

The split is visible even without division. The sign of \(o-m/4\) is positive on 1235 and negative on both other guides, with absolute margin above .0065. Absolute errors at most .005 on both unconditional probabilities preserve it. These are ideal probabilities and required resolutions. The later visitor echoes require separate copies. This comparison fixes their input overlap provided the colour transport remains the same.

## Can the relative frame be checked independently?

The native exchanges transport the colour unchanged up to the meetings. To test a possible relative misregistration, replace **both** launch rays by port 1, then 4, then 6 on separate trials. None occurs in the table. Under a fixed relative unitary U, each zero odd rate forces U to preserve that ray up to phase. Their pairwise squared overlaps are all \(a=(3-\sqrt5)/10\). Their Gram matrix has least eigenvalue at least \(1-2\sqrt a>0\), so they span, and the nonzero overlaps force a common phase. No absolute frame is fixed. A unitary preserving only two rays can change phase on their orthogonal complement. Negating the complement of 1 and 4 passes both checks yet changes the 8,0 overlap from .07639 to .74953. The 6,6 overlap falls to .41075. Within just the [proper cell relabellings](../../CHARTS.md), two nonparallel aligned rays already fix the rotation.

This check is stable in the fixed unitary class. If each conditional odd probability is at most e, each unit test vector differs from its image up to phase by at most \(2\sqrt e\). Pairwise inner products then bound differences of those unit phases by \(4\sqrt{e/a}\). Dividing the Frobenius bound on the three column errors by the least singular value gives
\[
 \min_\phi\|U-e^{i\phi}I\|_{\rm op}
 \le 2\sqrt{3e}\,(1+2/\sqrt a)/\sqrt{1-2\sqrt a}.
\]
This also bounds each squared-overlap error by the pure-state trace distance bound. At \(e=10^{-4}\) it is below .43, less than half the separation \(1-a\).

For two **independent** unknown trace-preserving channels at the meeting, add tests 1,4 and 1,6 giving squared overlaps a. Exact unit agreement on matched probes forces the two outputs for each tested ray to be the same pure state. Each channel's isometric lift therefore sends each test vector to that output times a unit environment vector. The two cross tests preserve the modulus of the input overlaps, forcing the environment vectors parallel. Spanning then gives a common unitary up to phase. Without the cross tests a reset of both colours passes all three equalities. This argument requires fixed channels independent of the compared inputs and label-independent meeting success. It does not identify arbitrary correlated processing at the detector.

## 2b · Which geometry follows?

For circular colour projectors in directions u and v the [projector formula](../../../reciprocal_seam/particles/standard_model/gauge_mass_constraints.py) gives \(\xi=(1+u\cdot v)^2/4\). The measured outer dot is therefore \(-1/\sqrt5,1,1\). Reversing both probes preserves it. In particular the equal versus unequal direction test agrees with the [independent one-write field comparison](guide_scale.md). The paired directions do not by themselves locate an origin or fix translations.

* Using full unit directions as additive steps, consecutive dots are \(1/\sqrt5\) in the registered cell. Thus square 25 is \(1+4/\sqrt5+4\sqrt{\xi}\), or 3.89443, 6.78885, 6.78885.
* Subtract the mean of each alternating triad and renormalize each step. The three planar directions have mutual cosine −1/2. With the same port settings and measured overlaps this gives the field squares 4, 7, 7.

Both choices preserve whether steps 23 and 45 coincide. The full directions here describe forward steps. Reversing a whole transported frame requires [a separate check](ruler_trial.md). For the [two-sided sign test](../row_26/profile_area.md) even an unknown common positive definite quadratic form preserves the zero versus positive distinction once distinct directions give distinct additive displacements. The correspondence between colour preparation and displacement still needs a physical calibration. Neither observer time per count, circumference nor a change of geometry under the neutral drive follows here. The meeting probabilities themselves are independent of that drive.
