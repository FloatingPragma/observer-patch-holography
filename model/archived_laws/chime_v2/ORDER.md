# What the receipt order tells a Chime II observer

**2b · Emergent consensus universe.** On each of four settled histories there is a set of 18 actual packet events for which an exact common-version light-cone chart needs precisely three spatial coordinates. Flat and expanding de Sitter charts both work there. A second set of four homes on each of those same histories **rules out extending that chart class to all deliveries**, even with arbitrary common step lengths and any number of Euclidean spatial coordinates.

[Reader](order.py) · [Smallest complete example](order_data/level0.json) · [Certificates and record hashes](order_data/results.json) · [Chart criterion in the spacetime paper](../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L253)

## Which events agree

The input is one [primary history](records/) per level, with load seeds 1801 through 1804. The four histories remain separate. The first and last receiver compare all signed pointers and each local history is checked against its partners. We replay the same packets for every named witness receiver. The routes beyond the original stored receipts are deterministic reconstructions from these records and the version rule. No new wave, clock or matched trial enters.

The causal set here is the transitive closure of selected local service, completion and message dependencies. `events(log,tape)` streams IDs and parents in a linear extension. In [the 20-home export](order_data/level0.json) each entry gives an ID and zero-based indices of its parents. File position has no clock meaning.

* A load ID gives a pass and both homes. It joins the two mirrored comparisons once. At either home its local count is three times the previous pass count plus the partner's one-based slot. The two previous local comparisons are parents when present. The first rate service at a corner uses the gains of its incident homes, each obtained from that home's last three comparisons through the [preparation rule](../chime/memory.py).
* An edge ID gives the count, half and edge index into the meter file. It names one report with two opposite signs. Rate IDs give count and corner. The count starts at one and the file row at zero. The three terminal records are the early reading, kick and late reading at the corner. The [protocol](meters.py) orders those services on the custodian's clock. Each home closes a count after its assigned readings and requires the preceding counts of itself and its three neighbours. The [acknowledgement log](../chime/ticks.py) and [packet custody](../chime/delivery.py) determine these links.
* Delivery version zero is the completed packet at its own home. Later versions read their own and their three neighbours' previous versions. Every packet records its opening address. Duplicate copies preserve that identity. The first arrival table is replayed independently by propagating minimum counts and by routing actual packet references.

This is a projection. It omits stop-flag relays, the separate entropy header, unrecorded meter operations and dependencies internal to a comparison. Unrelated pointer events in this projection need not be physically spacelike. No measurement of proper time, volume density or propagation speed follows from counting these events.

| Homes | Events in projection | Delivery events | Comparable delivery pairs | Incomparable delivery pairs |
| ---: | ---: | ---: | ---: | ---: |
| 20 | 694 | 120 | 3,320 | 3,820 |
| 80 | 23,006 | 960 | 174,440 | 285,880 |
| 320 | 174,758 | 7,680 | 10,264,140 | 19,223,220 |
| 1,280 | 3,426,822 | 61,440 | 631,941,900 | 1,255,464,180 |

Write \(d_{ij}\) for the first version at which home \(j\) has packet \(i\). For different delivery events, \((i,s)\prec(j,t)\) exactly when \(t-s\ge d_{ij}\). Each read crosses at most one link and may stay home. Induction on the version difference gives both directions. No edge goes from a delivery back into the services. For an ordered pair of homes the number of strict comparisons is \(b(b+1)/2\), where \(b=D+1-\max(1,d_{ij})\) and \(D\) is the final version. The same recurrence holds on the isolated count acknowledgements because the only links between successive counts cross at most one neighbour. This second use of the same gateway rule supplies no independent optical calibration.

## An exact dimension witness

Test the paper's chart assumption. Give a home a fixed Euclidean position and version \(s\) a strictly increasing common conformal time \(T(s)\). Require ancestry **if and only if** the later event lies in the future cone of the earlier one. This is a test of a proposed interpretation of the read order. A mere forward implication would allow one spatial coordinate.

| Homes | Four packet origins at version 0 | Receiver version | Equivalent acknowledgement counts |
| ---: | --- | ---: | --- |
| 20 | 0, 8, 11, 19 | 2 | 1 and 3 |
| 80 | 0, 22, 46, 74 | 5 | 1 and 6 |
| 320 | 0, 244, 256, 303 | 11 | 1 and 12 |
| 1,280 | 0, 353, 1029, 1173 | 23 | 1 and 24 |

The addresses were selected by searching for a finite witness. At each listed version, 14 receivers see exactly the 14 nonempty proper subsets of those four packets. The [certificate](order_data/results.json) lists their addresses in mask order, with weights 1, 2, 4 and 8 assigned to the columns. At version one only the four singleton masks occur. All 153 pairs of the selected events are checked. There are 28 causal pairs and 125 unrelated pairs.

**Lower bound.** If the four simultaneous sources \(x_i\) lay in a Euclidean plane or line, there would be nonzero coefficients \(a_i\) with \(\sum a_i=0\) and \(\sum a_ix_i=0\). For any receiver position \(y\) and elapsed conformal time \(r\),
\[
\sum_i a_i(\|x_i-y\|^2-r^2)=\sum_i a_i\|x_i\|^2.
\]
The left side is strictly negative for the receiver hearing exactly the positive coefficients, and strictly positive for the one hearing exactly the negative coefficients. This contradicts the constant right side. The common source cut matters.

**Upper bound on these 18 events.** Take the four vectors in \(\{-1,1\}^3\) with coordinate product +1. Place the receiver for each subset at its centroid. For singleton masks the receiver is the original home. Member distances squared are at most \(8/3\), and excluded distances squared at least \(16/3\). All positions within each cut differ. A flat chart with time gap 2 works. In the flat slicing of de Sitter with arbitrary fitted units and radius 8, the same positions and comoving proper gap 2 give conformal gap \(8(1-e^{-1/4})\), between \(7/4\) and 2. This also works. The construction demonstrates compatibility. It measures no curvature.

## Why the same interpretation fails on the complete history

For each row the first two homes and the last two form diagonal pairs with first count \(D\). The four cross counts are \(p,q,q,p\), as recorded in the full submatrices. This second certificate tests every possible placement, independent of the tetrahedron above.

| Homes | Addresses in diagonal order | D | p | q | \((D-1)^2\) | \(p^2+q^2\) |
| ---: | --- | ---: | ---: | ---: | ---: | ---: |
| 20 | 0, 13, 2, 11 | 5 | 2 | 3 | 16 | 13 |
| 80 | 0, 52, 23, 71 | 11 | 5 | 6 | 100 | 61 |
| 320 | 0, 208, 296, 104 | 23 | 10 | 13 | 484 | 269 |
| 1,280 | 0, 832, 1184, 416 | 47 | 18 | 29 | 2,116 | 1,165 |

In any Euclidean dimension the sum of the two squared diagonals is at most the sum of the four squared sides. Their difference in the latter direction is four times the squared separation of the diagonal midpoints. For equal steps the last two columns contradict this inequality. For nonincreasing steps use the mean of the first \(D-1\) steps as the unit. Diagonals exceed \(D-1\), and final windows of length \(p,q\) give side bounds \(p,q\) because their average step is at most that unit.

Even arbitrary strictly increasing common times fail. Let \(S\) span all \(D\) steps, let \(e\) be the smaller of the first and last steps, and set \(W=S-e\). Both diagonals exceed \(W\) because neither pair communicates in either window of \(D-1\) steps. Write \(x,y\) for the shortest spans of \(p,q\) steps. The side lengths are at most \(x,y,y,x\). Since \(2p\le D-1\), \(2x\le W\). Since \(p+q=D\), \(x+y\le S\). A \(q\)-window missing both endpoints gives \(y\le S-2e\). Averaging these two bounds on \(y\) gives \(y\le W-x/2\), hence \(x^2+y^2<W^2\), again impossible. The same exclusion allows an additive offset per home since reciprocal tests of each window enforce both signs of the offset difference. The acknowledgement log also has enough counts for this extension test on levels 1 through 3.

This excludes treating the entire copying order as exact light cones at fixed Euclidean positions under those clock assumptions. Moving receivers, more general clock assignments, curved spatial slices or a field-based decoding of other events are separate questions. The delivery order is unchanged if the meter values change with identical packet routing. To select a physical de Sitter description, observers still need identified optical events and independently calibrated durations or volumes on the same domain.

Reproduce from the repository root with `python3 -B -m model.candidate_laws.chime_v2.order`.
