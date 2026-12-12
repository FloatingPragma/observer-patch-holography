# Can booked exchanges make the prescribed field increments?

Every marked stock can return to its own observer and leave a prescribed integer circulation times its charge on the enrolled seams. The [cycle programme](cycles.py) realizes all 22 blocks of the [release preparation](PREPARATION.md) with **1,112,332 booked full exchanges**. No appointment depends on which stock a region holds. An observer need never read a colour or weak assignment to select the next operation.

The Level 1 chart of release `20261203-electric-seams-v1` contains 80 owners, 105 enrolled seams and 27 faces. The manifest SHA-256 is `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. [Cycle receipt](cycles.json) includes the sphere and Collider digests, edge order checksums and [input](impulses.json) hash. These appointments run on fresh copies of that wiring.

## One signed circulation

Order the enrolled edges lexicographically, orient each edge from smaller to larger address and call its two ends $a,b$. The [native columns](../../../particles/standard_model/quark_flavour/columns.mjs) verify for all 49 stock pairs that an exchange interchanges them with unit amplitude, no collar or coin, and adds $Q_b-Q_a$ to the outward electric record at $a$. Its partner at $b$ receives the opposite increment. This includes two vacancies, two identical letters and a double beside a vacancy. The appointment specifies a full exchange even when an ordinary primary service would do something else.

Take a spanning tree. On a path of $d>0$ edges in that tree, book the $d$ exchanges in order, then the first $d-1$ in reverse. The two end stocks trade places and each intermediate observer receives its original stock. A transposition of a position with itself needs no booking.

For one edge outside the tree, place the stock of the marked source $u$ at $b$ by such a transposition. Use a second transposition to put the known vacancy from owner 1 at $a$, following its moved address if necessary. Book the edge $a,b$ once and then the transposition on the tree path between its endpoints. All stocks have returned to their placed positions. The edge records $Q_u-Q_1$ while every other edge outside the tree records zero. Repeating the lap and undoing the placements preserves that count. Interchanging the two placement destinations reverses its sign.

Write $C$ for the [oriented face matrix](../weak_partner_binding/measure.py) and $F_{t,u}$ for the vector of 27 input coefficients at comparison $t$. On each edge outside the tree use the corresponding entry of $CF_{t,u}$ as the signed lap count. After the placements are undone every stock returns, so every owner's net change of outward sum vanishes. The requested current also has zero outward sum because each face boundary closes. The difference between the two currents is supported only on the tree. At a leaf, zero sum makes its unique tree contribution zero. Deleting leaves proves equality on every seam.

With $Q_1=0$ this writes exactly

$$
\Delta E_t=\sum_{u\in(0,3,16,4,7,8,9,6,11)} Q_u C F_{t,u}.
$$

The word after the services uses $t=0,\ldots,10$. The word before the services reverses the entire booking list, using $t=10,\ldots,0$ with a negative increment and the opening charges. The two blocks at $t=0$ sit on opposite sides of the service and herald operations. Only the booking list is reversed. All 20 intervening field comparisons run forward in the [release calculation](measure.py). The cycle proof concerns each booked block between field comparisons. Field evolution after each individual exchange would define a different experiment.

## How the receipts check the construction

The programme chooses the least total exchange count among the 80 breadth-first trees with neighbours in increasing address order and this placement rule. Ties use the smallest root address. Root 13 gives 26 edges outside the tree. Each half has 2,471 nonzero source and edge instructions, 20,670 laps and 556,166 exchanges. Owner 11 participates most often, 59,692 times per half. These are cycle costs only. The two material services and coherent filters have separate costs. Each appointment is encoded as one byte giving its zero-based index in the ordered edge list. The receipt hashes each block in both directions and both complete lists.

The replay gives each of the 80 initial stocks a distinct formal charge. Every exchange moves the two identities and writes their signed difference into a coefficient table with one row per seam. The check requires identity of the final permutation and the exact coefficients of **all** charges, including the compensating coefficient at owner 1. It checks both directions in each block. This covers arbitrary inputs, including equal charges and superposed material alternatives by linearity of the exchange operations. The opening inventory and all 162 closing charge assignments pass separately. An independent numerical pass applies the returned Collider columns at every booking for the opening with doubles at 0 and 9 and for one closing word in each probe sector. The two closing words place their weak stocks away from the three centres.

Replacing one tree return by a second direct crossing preserves every final stock but changes 15 seam readings by one raw unit on the first closing word. Filling the supposed vacancy with a lower weak stock keeps the permutation and changes 1,090 comparison and seam entries, with maximum magnitude 468 raw units over one half. The programme therefore tests both the route and the vacancy reference.

The apparatus supplies the appointments and the intervals without free field evolution inside a block. Its schedule is independent of the labels. A copy of intermediate electric readings on the coherent arm could distinguish alternatives. Use separate copies to check those readings. This construction establishes the circulation inputs of [the field comparison](readings.json). It does not imply an autonomous preparation, a lifetime or a limit on work expended during preparation.

From the repository root, set `ARCHIVE` to the release's `observations` directory. The verifier accepts `--ldc` for a Collider checkout other than `../large-defect-collider`.

~~~sh
python -B -m model.candidate_laws.reciprocal_seam.openwave.row_13.gradient_release.cycles --archive "$ARCHIVE"
~~~
