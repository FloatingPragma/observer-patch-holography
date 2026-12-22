# Can one observer tell whether three halves have separated?

**Yes.** On observer 0's first question on the face through homes
0 to 4, the probability of a conclusive separation report is greater
than 0.0268. On its 4,096th such question the prediction is $15/308$
to within $10^{-12}$. A model keeping the occupied homes connected
would give zero at both times. Three independent walkers would give
a limiting probability of $9/160$.

These are [finite calculations](binding.py) on [Duet](../SPEC.md).
The [receipt](binding.json) includes an example of the decisive
report checked with both ready and wait answers.

## 2a · A local detector

Start with single loads, zero signed edges, upper hands $e_4$ and
one extra reserve half each at 0, 1 and 2. All other homes are at
the floor. Release the three together with no further steering.
Observer 0 counts its questions on the specified face, keeping
waits. At each such question it sees all five incoming prices.
Double the prices and subtract six to count surplus halves.

Score a hit if there are exactly two halves on the face, **one at
each end of a diagonal**. The third must be outside. The only
common neighbour of the two endpoints is on the face, so the
occupied homes cannot form a connected set. The executable checks
this implication on all 1,540 placements, including all 140 with
connected support. As a control, rejecting payments that disconnect
the support would prevent every hit. The detector misses some other
separations.

**2b · Agreement.** All five participants see the same price word
at this comparison. They can match its occurrence on their separate
lists. They need no distant time slice or ordering of earlier
independent moves. No distance in metres follows from adjacency.

## 1 · The first and the late predictions

Let $p=\exp[-(3-\gamma)/16]$ and $z=\exp(-1/32)$. At surplus $n$ the
ready probability is $pz^n$ regardless of the turns. In units of
1/600 per proposal a directed payment from an occupied home $i$ to
a neighbour $j$ has rate $p^2z^{n_i+n_j}$. The face has rate $h=12.5$.
Other offers can intervene without changing the placements.

One sufficient history is a payment from 1 to 5 before any other
payment or probe, then a probe before any further payment. This
reports the word $(7,6,7,6,6)$ in doubled prices. There are five
outward and four internal directions at first, then nine outward
directions. With $a=p^2z$, the probability of this history alone is

$$
\frac{a}{h+5a+4az}\frac{h}{h+9a}>0.0268 .
$$

Let $L$ be the weighted graph Laplacian on placements with these
payment rates. Rates agree in reverse because the endpoint surplus
sum stays fixed. The placement graph is connected. Summing proposals
to the next face question gives the transition matrix
$(I+L/h)^{-1}$. Uniform weight on the unordered placements is
stationary. Five diagonals and 15 possible outside homes give
75 hits out of 1,540. Giving the three halves independent motion
instead gives six label orders per hit among $20^3$ placements.

For a finite error bound, first let three labelled walkers move at
unit rates. Their Laplacian is a sum of three single-walker
Laplacians on separate factors. Its gap exceeds $3/4$ by the
[exact elimination](row_04/persistence.py). Lift a function of
placements to ordered triples. A placement has multiplicity
$m=3!/\prod n_i!$. The sum of squared deviations minimized over
constant offsets can only increase under lifting since $m\ge1$.
Each directed payment contributes $m n_i\le6$ times its unweighted
squared difference. Hence the unweighted placement gap exceeds
$(3/4)/6$. Every payment weight exceeds $5/6$ since
$p^2 z^3=\exp[-(2(3-\gamma)+1.5)/16]$ and $\gamma>2.5$.

The weighted gap therefore exceeds $5/48$. Each probe contracts the
nonconstant part by at most $120/121$. From any fixed starting
placement, total variation at probe 4,096 is at most
$\sqrt{1540}(120/121)^{4096}/2<10^{-12}$. This bound concerns
uninterrupted evolution. The earlier two-half records ended at
reunion and cannot estimate this late probability.

## Which binding claims survive?

The [particle paper](../../../../paper/deriving_the_particle_zoo_from_observer_consistency.tex#L1395)
requires separating the energy of a free pattern from its field.
[Internal energy and inertia](../../../../Lean/Geometry/InternalEnergyInertia.lean#L10)
assumes a composite action. Here the reserve energy above the floor
is exactly $3/2$ for both a cluster and a separated preparation.
Every placement is reachable at this same cost. This energy meter
therefore gives a zero breakup threshold for contact clusters. The
same argument holds for any positive number of excess halves with
single loads and frozen links. A finite sequence of neighbour payments
connects any two distributions, each payment has positive probability
and the total surplus is unchanged.

* **OW-13 to OW-15.** The test excludes permanent contact binding of
  these three deposits. A baryon comparison needs three independently
  identified quark responses, a measured threshold, charge profiles
  and two rest energies. An extended or repeatedly reforming composite
  remains possible.
* **OW-16 and OW-17.** This ledger gives no energy difference between
  two clusters joined and apart. Test calibrated nuclei against their
  separated products and resolve a quadrupole, transitions and halo
  lifetimes on the corresponding preparations.
* **OW-31.** A fixed total price alone cannot distinguish discrete
  internal levels. Test a bound emitter and predict a new transition
  from a separate energy measurement.

No statement here identifies a reserve half with a quark or with
any charged species. The [outgoing comparison](OUTGOING.md) shows
how the same transfer rule can give a strong coincidence signal
without a persistent contact bond.
