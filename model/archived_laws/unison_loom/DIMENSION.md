# Four measurements that force a third spatial direction

**A finite result for the order of the readings.** Each of four
settled Loom spheres has 32 recorded hand measurements whose
commitment dependencies have an exact description by direct light
cones in three spatial dimensions. A plane cannot do this, even
with arbitrary event times and moving observers. The proof uses
neither a surface field nor an assignment of volume to records.

The word **exact** matters. Every dependency must be causal and
every incomparable pair must be spacelike in one conformal
Minkowski chart. The records establish the dependency order.
The [detector comparison](PHASE_COPIES.md) finds effects
on shared loop readings that the parent paths alone
cannot explain. The minimum dimension concerns this representation
of the selected order. No claim about the dimension of every
possible geometry follows.

[32 measurements on each sphere](dimension.json) · [Sign replay](dimension.py)
· [Proof in Lean](Diamond.lean) · [A larger reconstruction](DIAMOND_SKY.md)
· [Order and volume](DIAMONDS.md) · [Plan in stages](DIAMOND_PLAN.md)

## 2a · Read a comparison

On L2-6093, home 32 recorded plus at its local version 8.
Four homes recorded minus at local version 15. Two of those
commitments depend on 32's earlier sign. The other two do not.
A later minus at home 25, version 22, picks out exactly the
same two among the four.

| Middle home | Sign | Changing 32's earlier sign changes this commitment | Changing this sign changes 25's later commitment |
| --- | --- | --- | --- |
| 49 | − | Yes | Yes |
| 26 | − | Yes | Yes |
| 215 | − | No | No |
| 117 | − | No | No |

The test compares **what is committed** at 25. Changing the
earlier sign leaves the later detector result itself unchanged.
The reference to the predecessor changes. The other commitments
and settings in the delivered journals let each receiver check
the comparison. A digest by itself does not reveal a remote sign.

From the repository root, run
`python -B -m model.candidate_laws.unison_loom.dimension_view loom-dimension.html`.
Open the file offline and select a settlement and a subset.
The [reader](dimension_view.py) verifies the displayed examples
against both deliveries. Rotate the tetrahedron to see how
one possible assignment predicts the indicated subset.

## 1 · How to check the alternative sign

Use the [existing random settlements](manifest.json), each
with 320 homes, after full delivery to 0 and 319. Check the
receipts and reconstruct the active commitments from the
[received payloads](journal_range.py). A version takes the
previous commitment of its own home and each neighbour as
parents. Only active writes enter. No new sphere is generated.

Choose four middle reports at one local label. Require every
nonempty proper subset to occur twice. An earlier report can
reach precisely that subset of the four. A later report is
reachable from precisely that subset. Require every earlier
report to precede every later one and require incomparability
within each of the three groups. The [search](dimension.py)
uses address, version, parents and whether a measurement took
place. It never selects on plus or minus. The groups contain
14, 4 and 14 reports. Labels can differ within an outer group.
This is an existence search on data studied before.

| Settlement | Middle label | Four receiving homes in order |
| --- | ---: | --- |
| L2-6093 | 15 | 49, 26, 215, 117 |
| L2-7093 | 13 | 264, 159, 257, 284 |
| L2-8093 | 13 | 151, 69, 176, 24 |
| L2-9093 | 16 | 291, 31, 231, 178 |

Each selected sign has both outcomes in the support of the
[calibrated analyser](CLOCK_FIT.md) at the instrument's
specified phase. The two signs reset to the same preparation.
Neither sign affects the subsequent load comparisons, link
evolution, consent or stop. Reverse one sign, hold every other
reading fixed, and recompute the affected commitments. In all
four panels this gives exactly the indicated dependencies in
all 496 unordered pairs per panel, 252 ordered and 244
incomparable. Each change is a legal alternative. The
[stored rows](dimension.json) give the actual version, home
and sign, the calculated probability of plus and a row of
effects for each change. A one in column j means that the
commitment at j changed in this replay. Diagonal entries
are suppressed.

## 2b · Why two dimensions fail

Work in one chart with light speed one. Write the four events
as \(p_i=(t_i,x_i)\). If the positions are in a plane, the
four columns \((1,x_i)\) are linearly dependent. Some real
weights \(w_i\), of both signs, satisfy

\[
 \sum_i w_i=0,\qquad \sum_i w_i x_i=0.
\]

For an event \(z=(t,x)\), put
\(Q_i(z)=|x-x_i|^2-(t-t_i)^2\). In the proposed reading
\(Q_i\le0\) for a comparable pair and \(Q_i>0\) otherwise.
Take the weighted sum.

\[
 F(z)=\sum_i w_i Q_i(z)
 =\sum_i w_i (|x_i|^2-t_i^2)+2t\sum_i w_i t_i .
\]

This is one affine function of time alone. Choose a time cut
after all earlier events and before all later events. Such a
cut exists since every earlier event precedes every later one.
No synchronization of home clocks is required.

Take the subset of strictly positive weights. On either side
of the cut an event picks out exactly these positions. Positive
terms have nonpositive gaps. Negative weights multiply strictly
positive gaps. Thus F is strictly negative on both sides and
at the cut. Using the subset of negative weights makes it
strictly positive at the same cut. This is impossible.

[Diamond.lean](Diamond.lean) proves the dependence, the signs,
the affine identity and the contradiction in `no_plane`. A
one-dimensional spatial embedding would embed in a plane
as well. The argument applies in a causally convex chart
with the same light cones, including a flat slicing of
de Sitter space. It does not exclude a different global
topology, indirect routes, selective signalling or general
distorted cones.

## How three dimensions suffice

Assign the middle events time zero and positions at the four
sign triples \((\pm1,\pm1,\pm1)\) with positive product.
For a group of k vertices, place its earlier and later events
at their centroid at times −2 and 2. The squared distances to
an included and an omitted vertex respectively are

\[
 4-4/k\le8/3,\qquad 4+4/k\ge16/3 .
\]

The squared light distance is 4. All centroid pairs are at
most \(2\sqrt3<4\) apart, and all centroids on one side are
distinct. This gives all the required relations. The
[integer check](dimension.py) uses units of one third.
The times and positions here represent order only.

## What changes the result?

* One additional or one fewer label of reach can change the
  signed panels. A separate search keeps a full label of
  margin in every comparison between different versions.
  It succeeds on each settlement for commitments without
  requiring a sign at every selected event. This margin
  concerns a change of one in a pair's lag. It does not
  cover independent shifts of both endpoints. Simultaneous
  labels at different homes remain incomparable by convention.
* Counting possible influences through ordered contacts and
  shared loop readings as in [the moving clock test](MOVING_HAND.md)
  changes 96 to 118 relations on the original panels. A fresh
  search finds other complete panels of actual sign readings
  for that wider order. Their extra arrows are potential
  influences. The sign reversal tests the narrower parent
  order. Removing first-arrival ties gives other panels too.
* Counting [every scheduled consent relay](CONSENT_ORDER.md)
  puts every earlier label before every later label. It
  makes this pattern impossible. A fixed set of simultaneous
  distinct points in a short interval on one line, with
  enough time between labels, already realizes that order.

The [independent checks](test_diamonds.py) propagate sets of
sources directly through the parents and compare the event
matrices with the stored effects and the tetrahedron. A real
measurement at each selected event is important. So is the
separate physical question of which absent dependencies are
valid evidence of spacelike separation.
