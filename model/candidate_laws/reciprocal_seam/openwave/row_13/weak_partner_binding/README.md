# How far apart can the weak partners be?

Observers 0, 4, 9 and 37 can compare two strict writes on the complete Level 1 sphere. Immediately afterwards their common return port is dark. The same reading can occur on two independent pairs. Adding one comparison between 4 and 9 opens a previously absent weak assignment. A dark return **together with all six new weights** then bounds how much separating the four owners costs in registered field work. The bound is on a particular intact signal. A disconnected preparation also passes, and passing the comparison exactly depends on when it is read.

[Design](DESIGN.md) · [Reader](measure.py) · [Records](readings.json) · [Integer inequality](Bound.lean) · [Release with two quadratures](../persistent_comparison/README.md)

## Comparison

Call the four owners A, B, C and P. In the connected trial, A, B and C each have two neighbours carrying the six prepared colours, respectively (3,16), (7,8) and (6,11). P is an exterior weak probe. The 48 signed colour words are the [projected colour source](../recovered_constituents/README.md). A double and a vacancy undergo primary repair on AB, and another such pair on CP. All four orientations of the doubles are tested. There are no other initial stocks. The initial facing readings use the least squared electric field at those certified charges and zero magnetic mean. This is a prepared reference. The two strict writes, all collar outcomes and the whole exchanges are checked on the Collider columns. Coherent path control, the calendar, action and ground reference are [supplied](../../../SPEC.md#declared-construction).

Use fresh copies. Call the probe outcome s = 0 for upper and s = 1 for lower. Exactly one of A, B, C has the same weak label as P. Call it i. With two colour tips included, the groups register +2/3 for an upper and −1/3 for a lower. Their sum is respectively 0 or +1, balanced by P. No weak assignment or collar is discarded. Compare the two possible signs of idle against a whole exchange of B and C returned along 4–7–6–9. Each intermediate label comes back. The oriented electric shifts are retained.

| Preparation | Weight given two writes | Signed relative amplitudes in order A, B, C at either s |
| --- | ---: | --- |
| Before the comparison | 1 | (1, −1, 0) |
| Even | 3/4 | (2, −1, −1) |
| Odd | 1/4 | (0, −1, 1) |

The two probe readings have equal weight. The sign common to each row can be ignored. Now recombine the three paths exchanging P with A, B or C in equal amplitude. The paths to P follow 0–4–7–6–9–37 or its tails. The common probability is zero for every row. Copying the initial probe gives 2/9, copying the path gives 1/3 and keeping just one sharp assignment gives 1/3. Changing only B's path to 4–8–11–9–37 gives 5/27 for the even row with distinct sharp link records.

## What the dark result proves

For every final assignment (s,i), the three histories at the common port start at (s,i) and the two (1−s,j) with j different from i. Their norms in the even trial are proportional to 2, 1 and 1. Zero probability means that their vectors sum to zero for each final assignment separately. Equality in the triangle inequality forces the three complete records after translation to coincide up to phase. This uses the measured weights, the equal-arm comparison and a unitary, unrecorded return. It applies also to a common purification. In a comparison with finite errors, if the three unit vectors are signed so the residual is r = 2x − y − z, then ‖x−y‖² + ‖x−z‖² = 2 Re⟨x,r⟩ ≤ 2‖r‖. Exact equalities below use exact probabilities. For the finite circuit these are checked before the vacuum calculation.

Let Rᵢ be the signed integral seam current of the chosen path from i to P. Use the calibrated weak charge as unit. Translation into any given final assignment leaves the original probe branch in place and translates the other two by the corresponding signed R. Equating these three returns for each output fixes the six electric offsets from their common mean as

    δ(s,i) = (1−2s)(2Rᵢ − R_A − R_B − R_C)/2.

Indeed translating each offset by its exchanged unit gives the same target for that output. The graph joining the six assignments through shared outputs is connected, so two solutions differ only by a common shift. The magnetic record is common. The reader checks this formula against every native arm. In the original two-pair preparation the excess is instead (‖R_A−R_B‖² + ‖R_C‖²)/8. The common path between the pairs cancels, allowing the pairs to be placed arbitrarily far apart on larger charts.

For the even trial write w = (4,1,1)/6. The central field comparison uses the conserved form of the [face step](../../../SPEC.md), divided by 18 in raw thirds. With zero magnetic mean this equals half the squared electric field in weak units. For a common magnetic record its cross term is linear in E, so subtracting the work of the mean leaves V = Σᵢ wᵢ ‖δ(0,i)‖²/2. For a fixed probe alone, the variance is Σᵢ<ⱼ wᵢwⱼ ‖Rᵢ−Rⱼ‖²/2. Integer currents across successive distance cuts give ‖Rᵢ−Rⱼ‖² at least the shortest enrolled distance between i and j. Distances here count seams on the measured graph.

On one seam with path counts a, b, c the joint contribution times 48 is

    4(a−b−c)² + (b−a−c)² + (c−a−b)².

Every used seam contributes at least four, and at least six on odd total current. [edge_floor](Bound.lean) proves this for arbitrary signed integer counts. The union of used paths joins the four terminals. The odd subgraph has those four as its odd-degree vertices, so it contains a pairing by edge-disjoint trails. If L counts the used seams and M is the shortest total pairing distance, 24V ≥ 2L + M. Here M = 2. The tested five-seam trees attain V = 1/2. The measured variance therefore allows at most five seams, including the paths to P. The receipt's max_hops uses total work less the minimum mean work **for that layout**. Moving the charges changes that minimum. Even at unknown positions the mean work is nonnegative and the four weak owners have average total −2, crossing at most twelve edges. Cauchy gives a minimum mean work of 1/6 on this trivalent graph if the six tips are distinct and outside. At total work 0.919355 this weaker bound allows up to eight used seams.

## Controls and limits

All four earlier [two-write templates](../../../particles/standard_model/quark_flavour/PAIR.md) occupy two or three components. Of 7,017 direct layouts in the stated edge orientation 537 are connected. The first connected trial and a disconnected comparison give the following readings for doubles at A and C. The comparison was selected after inspecting costs. The optimized column replaces the common mean by its gradient minimum while retaining all six relative displacements.

| A, B, C, P | Neutral work | Positive work | Joint | Optimized joint |
| --- | ---: | ---: | ---: | ---: |
| 0, 4, 9, 37 | 0.720033 | 1.118677 | 0.919355 | 0.850376 |
| 57, 77, 9, 37 | 0.797467 | 0.930755 | 0.864111 | 0.793896 |

The comparison limits the range of the four terminals while their full relation survives. It does not force the six colour tips to stay close. The cheaper disconnected comparison gives a concrete counterexample to inferring a spatial threshold from this port alone.

Let each participating observer advance one field comparison on its own record under c3. This is a continuing test with no booked exchange during the wait. Repeating the common comparison without an inverse gives 1/3 when every distinct link field is recorded sharply. With the specified regular Gaussian ground reference and κ = 18, the probability is about 0.015506 for the connected A,C preparation. The code checks the one-step overlap both by the electric covariance and by the normal modes. A calibrated inverse restores the initial record in the exact classical recurrence. A free comparison has no such inverse. At the first step the magnetic difference is proportional to the curl of the earlier electric difference. A later whole exchange cannot change that magnetic reading. For exact darkness all the path differences it tests would have to be curl-free. A simple unit path is curl-free only when each of its edges is a bridge. Otherwise a bypass of a non-bridge edge gives a cycle with nonzero overlap, equivalently the unique unit current of least squared norm splits. The 26 independent face curls span the cycle space, and the largest bridge component has only three owners.

## Reproduction

Use the release and manifest digests in [readings.json](readings.json), a sibling Collider checkout and the Python model environment. From the repository root run the following with the observations directory as ARCHIVE.

~~~sh
python -B -m model.candidate_laws.reciprocal_seam.openwave.row_13.weak_partner_binding.measure --archive "$ARCHIVE"
(cd Lean && lean -DwarningAsError=true ../model/candidate_laws/reciprocal_seam/openwave/row_13/weak_partner_binding/Bound.lean)
~~~

The receipt records the graph, native reader and module hashes, exact rational energies and floating-point vacuum comparisons. The [longer comparison](../persistent_comparison/README.md) separates the loss of an exactly dark port from the survival of a measurable interference.
