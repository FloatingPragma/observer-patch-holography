# What would Ada see if the flashes travelled on a surface?

Five labelled flashes produce ten reports. Each writer could have heard exactly the two flashes named in its report. Can a two-dimensional space explain this? An ordinary plane cannot. A torus can. **With transparent light propagation, a surface explanation also predicts repeated images of at least two different flashes.** This gives a test on one receiver's clock.

This is a conditional prediction for an effective spacetime. It uses no conversion to seconds. The [published Universes readings](https://github.com/muellerberndt/universes/blob/21729d15d00cf973709c41dec8effdd68db150be/data/five-source-records.json) give pair labels and local counts. They leave the optical test open. A [separate memory experiment](../../candidate_laws/janus/signed_delivery/README.md) uses actual signed contacts after Janus v1. The final law remains open.

## 2b · From common events to a surface bound

Use $n\ge3$ distinct, mutually unrelated emission events. For each of $m$ different unordered pairs $ij$, identify an event $w_{ij}$ at which those two emissions lie in the causal past and **every other selected emission lies outside it**. Each pair gets one writer event, even when two readers keep copies. Count only incident sources in this graph. Test exclusivity at the writer before it forwards its report. A detector accepting only two labels, a missing packet or a page listing only fresh arrivals cannot certify this premise.

**Finite case.** Suppose each notebook orders all its entries, a report can be retained along that order, and all other dependencies cross an edge of a fixed contact graph. Then the graph of witnessed pairs is a minor of the contact graph. In particular it can be drawn on any surface carrying that graph.

To prove this, choose one causal path from each named emission to each of its witnesses. At every notebook visited, take its earliest event on the chosen paths. A source is first at its own notebook by incomparability. Every other first visit has a predecessor in a neighbouring notebook on a chosen path. Inherit that neighbour's colour, starting with distinct colours at the sources. The predecessor's first visit precedes the child, so this is a forest of connected colour classes. A colour can reach its first visit by waiting at earlier notebooks along the forest. It can therefore reach every chosen continuation through that notebook. Along the two paths joined at $w_{ij}$ only colours $i,j$ are possible by exclusivity. The joined path goes from one colour to the other. Contract each colour class to obtain the claimed edges. The proof uses all dependencies, including waits.

**Continuum case.** Consider any connected smooth globally hyperbolic 2+1 spacetime without boundary. Use the [Bernal and Sánchez splitting](https://arxiv.org/abs/gr-qc/0401112) into a surface and a time coordinate with timelike fibres. This is a tool for checking a proposed chart. The observer never reads that coordinate. The same minor argument applies.

1. Move each writer slightly to its timelike future. The two paths can be made timelike. The excluded sources stay excluded since their future cones are closed. Work with the finite witness list, with distinct projections of writers chosen away from sources. Source projections are already distinct by incomparability.
2. Perturb the finite set of smooth timelike paths slightly in the spatial coordinates, fixing their endpoints. Timelikeness is open in the first derivatives. Take regular projected arcs in general position away from assigned endpoints with distinct outgoing tangents there. Compactness and transversality give finitely many crossings. Subdivide the drawing at all crossings, including self-crossings.
3. At each subdivision vertex, take the earliest traversal along its timelike fibre. The incoming arc attaining that traversal has a preceding vertex reached strictly earlier. The same colour proof works because a signal may wait along the fibre. This gives an embedded minor. No caustic-free chart or static metric was assumed.

For a simple graph on an orientable surface of genus $g$,

$$
m\le 3n-6+6g.
$$

Indeed take a regular neighbourhood, connecting components by extra arcs if necessary, and cap its boundaries. A connected simple drawing with at least three vertices has at least three sides per face, counting bridges twice. Apply Euler's formula. For a noncompact surface this argument uses only a compact subsurface carrying the finite drawing. In particular 10 pairs on five sources exclude a sphere or plane. **25 pairs on eight sources exclude even a torus.**

## When the first receipt must be late

The [Universes relay example](https://github.com/muellerberndt/universes/commit/9207c310b917c59b6317b9e79822b533fa3e83ec) suggests a test in **any** spacetime dimension. Let $p$ be a release and $q$ its first recorded receipt at a listener. Suppose a smooth globally hyperbolic chart reproduces the causal order **in both directions**, including the recorded incomparabilities. If $q$ is on the future light front of $p$, the open interval between them must be a disjoint union of chains with no comparisons across chains.

Indeed [every causal curve between these endpoints must follow a null geodesic](https://arxiv.org/pdf/gr-qc/0609119#page=15). Through any interior event $c$, all continuations must agree. Attach each to the same segment from $p$ to $c$ and use uniqueness of geodesic continuation. The same holds backwards. Thus two incomparable events after $c$ and before $q$, or after $p$ and before $c$, force $q$ strictly inside the future cone. Two branches sharing only the endpoints would be insufficient, as opposite routes around a flat cylinder demonstrate.

If the preceding reading on the listener's timelike worldline lies outside the causal future, first geometric contact falls **strictly between those two readings**. This prediction needs neither the length of a tick nor a model of expansion. It gives no lower bound on the delay in seconds. A later null ray may still reach $q$. If the records omit possible influences, the chart may order the branches and the inference need no longer hold.

[Janus v1 test](../../candidate_laws/janus/test_five_sources.py) on the original settlements, before adding any memory. Mark the event of sealing a collection at each home. Take every other home's first collection containing that seal. In this part of v1 each shortest contact path gives a chain to first receipt. If the number of paths exceeds the number of distinct first hops or last hops, two share an interior segment and diverge or rejoin. Conversely an interior fork or join gives such a pair of paths. Home 0 reconstructs this test from the signed prefixes. A second calculation checks every interior layer against the senders' and listeners' actual collections.

| Homes | Seed | Ordered deliveries | Multiple shortest paths | Forced timelike | Forced timelike to home 0 |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 20 | 1044 | 380 | 80 | 20 | 1 of 19 |
| 80 | 2012 | 6,320 | 3,440 | 3,200 | 39 of 79 |

For instance seal 14 reaches homes 7 and 12 on their respective version 6. These entries are incomparable. Both reach home 4 at version 7, then home 0 at version 8. Home 0 lacks the seal at version 7. A faithful chart puts first contact between versions 7 and 8 there. A collection version names a local event. No light detector fired in this test.

## How the topology predicts light arrivals

Let $q$ be a late event at which Ada has received a copy of every writer's report. For each pair choose a common path from the writer to $q$, retaining earlier receipts along Ada's worldline. These choices give a list of routes from each source to $q$. Count the distinct ordinary homotopy classes with endpoints fixed (the deformations need not be causal) for that source, writing $k_i$ for the count. Here each source is incident to at least one pair.

Choose one preferred route per source. Follow a route backwards from $q$ and the preferred route forwards. These loops generate a subgroup with at most $k=\sum_i(k_i-1)$ generators. In the corresponding connected covering space, lift the routes backwards from one lift of $q$. The common tails give a single lift for each writer. The subgroup choice gives a single lift for each source. All the exclusions persist under projection. **Lift first**, then make the small writer displacements for the minor argument. The displaced events need no new path to $q$.

The spatial cover has first homology over the binary field of dimension at most $k$, by abelianizing the generators. A compact orientable subsurface of genus $g$ in this cover contributes at least $2g$ independent classes. Its standard pairs of handle curves have nonsingular intersection matrix even in the ambient surface. Consequently the number of additional source images required on an orientable sheet is at least

$$
\sum_i(k_i-1)\ \ge\ 2\max\left(0,\left\lceil (m-3n+6)/6\right\rceil\right).
$$

For instance, 25 of 28 pairs require at least four additional images. If Ada first triggers the emissions at one event $p$, prefix one fixed path from $p$ to each source. With $r$ classes of resulting $p$ to $q$ routes, lift instead to the cover generated by their differences relative to one route. It needs at most $r-1$ generators. The same bound holds for $r-1$. At most one class is Ada's own timelike segment.

**Why count a light ray?** In the universal cover each source class gives a different lifted source reaching the same lifted receiver. The lifted splitting has Cauchy slices. An inextendible causal curve projects to one downstairs, since an endpoint downstairs would lift in a final evenly covered neighbourhood. Thus the cover is globally hyperbolic. If monitoring begins outside the source future, its closed future first meets the lifted timelike receiver by $q$. First contact cannot be timelike since timelike reachability is open. It gives a null geodesic by [Minguzzi and Sánchez, Proposition 2.31 and section 3](https://arxiv.org/pdf/gr-qc/0609119). Keep sources off the listening worldline. In the trigger test discard the local class, and use the other lifts of $p$ at launch. Different classes cannot arrive at the same event with the same incoming bearing, by uniqueness of the backwards geodesic and absence of causal loops.

This proves a geometric flight for each class. Counting it as a click requires an omnidirectional tagged emission, propagation on those null rays, transparency, known sensitivity, angular and timing resolution, and a complete listening interval. Check whether an opaque segment, interference, detector dead time, a local reflection or a repeat emission would give the same reports. Without quantitative loss and resolution bounds an absent second click gives no exclusion. A single time bin may contain two bearings.

On a flat torus with arbitrary positive conformal scale factor and a comoving listener, a triggered complete five-source test has an even stronger prediction. The route translations must span two lattice directions, else they lift to a planar cover. Two independent translations fit inside the available conformal travel distance. Their negatives also fit, giving at least four nonzero returns in two antipodal pairs.

## 2a · Which two flashes and by when?

Here is a sharper prediction for all ten pairs on five flashes, including nonorientable surfaces. Write $d_e$ for Ada's first verified receipt of the original report on pair $e$ and choose the earliest incident receipt as the preferred route for each source. For coarse credits use the end of each indicated bin. Two **different** tags have multiple images. At least one does by $D$ and the other by the last receipt, where

$$
D=\max_{e\cap f=\varnothing}\min(d_e,d_f).
$$

**Proof.** Work modulo two on the spatial surface. Let $D_{ij}$ be the projected path from $i$ to $j$ through their writer. Independent edges have disjoint projections. At a shared location, an earlier traversal could wait and reach the other writer, contradicting exclusivity. Small general-position approximations preserve disjointness of independent compact paths.

Place the five source points in convex position in a disk chart, possible by thickening an embedded tree through them and choosing coordinates. Let $B_{ij}$ be the disk chords. The closed cycles $C_e=D_e+B_e$ satisfy

$$
\sum_{\{e,f\}: e\cap f=\varnothing} C_e\cdot C_f=1
\quad\text{in }\mathbb F_2.
$$

Here the dot counts intersection parity. The projected independent paths contribute zero. For each projected path the three complementary chords form a triangle with both path endpoints outside, so the mixed terms sum to zero. The disk chords have five independent crossings. Compare the [plane parity lemma](https://arxiv.org/pdf/1805.10237#page=11).

Replace each chord by the two preferred projected routes joined at Ada. This adds a class $\lambda_i+\lambda_j$ to each $C_{ij}$, using any fixed connector from the disk to Ada. The sum is unchanged. For a fixed edge each of the other three vertices occurs twice on complementary edges. Each pair of distinct vertex corrections meets in six terms. After replacement $C_{ij}$ is the sum of the two incidence differences from the preferred routes, since the common writer tail cancels.

Some independent $e,f$ have nonzero intersection. Each therefore has at least one endpoint with a nonzero route difference. The endpoints are distinct. For edge $e$ both paths already reached Ada by $d_e$, since its preferred receipt was earlier or tied. Apply first contact to this earlier deadline. Likewise for $f$. This proves the claim without choosing the repeated tags in advance.

### Combining readers

Keep the same original writers and source legs for all readers. If three tags each give only one image to a reader by the last of their three pair receipts, the projected triangle of those three tags has zero homology. In the sum of the three paths the writer tails cancel and the paths from each tag agree in class. This constraint holds across readers even when they use different clocks. In particular consider an orientable surface and readers each seeing exactly seven images through their last receipt. Their repeated-tag pairs cannot collectively cover all five tags.

To see this, put an edge in a graph for each repeated pair. Its complementary triangle is null by the three unique tags. Choose a pivot vertex and take the other vertices' comparison paths along their edges to this pivot. Now the cycles on pivot edges vanish and the remaining six are the triangle classes through the pivot. The parity sum remains one.

* Three edges meeting one vertex would force three of the four triangles avoiding that vertex to vanish, hence the fourth by summing triangle boundaries. Pivot among those four vertices. Only a star could have nonzero cycles, contrary to parity.
* If there are no disjoint edges the degree bound already suffices. Otherwise call two disjoint pairs $AB,CD$ and pivot at $E$. Then $C_{AB}=C_{CD}=0$. After possibly exchanging $C,D$, parity requires $C_{AC}\cdot C_{BD}=1$. These two classes are independent on an orientable surface.
* For the reader repeating $A,B$, the three paths from $A$ through $C,D,E$ occupy at most two classes. Because those three other tags are unique, $C_{AD}$ is zero or $C_{AC}$. For the reader repeating $C,D$ it is zero or $C_{BD}$. Thus $C_{AD}=0$ and likewise $C_{BC}=0$. Each triangle avoiding $E$ contains just one of the two nonzero edges. No reader can therefore repeat $E$ as one of its two tags.

[Exact checks](test_five_images.py) include a torus attaining seven images with just two repeated labels and four self-returns. In an ordinary flat three-dimensional chart there are five images and no self-return. Both charts have the same ordering on **all 136 pairs** of the 17 events, including the trigger and deadline, with 51 strictly causal relations. In the torus example the two images of each repeated label arrive simultaneously from opposite bearings. The tests also enumerate the parity calculation in one symplectic coordinate pair.

## What the archive can predict

The [reader](five_deadlines.py) checks the source file by SHA-256. It uses only Ada's credits, keeping all ties. Of the 56 placements, 15 report every pair. They are all in the opposite mode. On Level 4 there are 10 of 16, on Level 5 there are 5 of 8, and on the Level 202 patch there are 0 of 4. Every complete case has $D$ strictly before the last receipt. For Level 5 seed 3 the two upper bounds are **205 and 259** on Ada's scale. An incomplete list does not imply a missing physical flight.

Run `python -m model.evaluation.universes.five_deadlines` for the table. Pass the original `five-source-records.json` path to verify the extraction as well. The data identify pages and acknowledgment credits. They contain no direct-ray catalogue, continuous listening guarantee, common trigger or certificate that each writer heard every causally accessible flash. The test therefore specifies the missing measurement. Neither these data nor the supplied charts establish the dimension of an observer's universe.
