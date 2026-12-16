# What can receivers on the surface reconstruct?

On a finite release tree each leaf counts the contacts on its
own link from a shared preparation. The **first occupied
contact in each direction determines the length of the path**.
The leaf records together determine the whole unit tree and
the cyclic order of the links at each fork. On four prepared
examples they predict 216 first-arrival probabilities of a
different charge. The same records can leave its later motion
ambiguous.

The [first arrival strengths](ranging/README.md) also
test a proposed spatial reading without using link lengths.
Even with independent gains at each leaf, inverse-square
dilution in three dimensions fails on all four guides.

On the calibrated trees, [two ballot orders](INVERSE.md)
resolve a stronger question. The leaf frequencies determine
every single-lower comparison on the chosen exterior, even
when an individual order cannot distinguish two preparations.

For a [strict birth on one unknown link](formation/README.md)
one order suffices on these guides. The same readers can
predict the work of changing the active links. On the four
whole spheres the [formation trails](formation/TRAILS.md)
specify which fields a replica must keep coherent. A
[motion control](formation/MOTION.md) shows how a supplied
electric background can pay for long flights.

On a [delayed cell instrument](dipole/README.md) the
neighbours recover a three-component response and use
it to predict work. [Additional offers](dipole/GATES.md)
make all twelve terminal probabilities accessible at
6,791 homes. A [reversible transfer](dipole/PAIR.md)
gives opposite signed readings whose common magnitude
is fixed by the cell response. The one-pair population
is unstable when the gateway reopens.

The [signed circuit reader](circulation/README.md)
compares charged transfer directions with the order
of two detector pulses. Its [return counts](circulation/VOLUME.md)
separate three coarse directions from six exact
integer sums. A bounded counter gives cubic growth.
The [energy comparison](circulation/ENERGY.md)
depends on the path used to maintain the electric field.

On the Level 202 cut [signed steps](routes/README.md)
confine endpoint readings to two planes. Keeping them
linear together with first-report distances requires
five coordinates on eight names. An [arrival
counter](routes/PULSE.md) and electric work recover
the same steps on 45 prepared paths. [Paired
marks](routes/DEPTH.md) recover depth through joint
measurements, with a bound on how compact those
marks can remain during refinement.

[Protocol](PLAN.md) · [Inference](decode.py) · [Preparations and
tests](leaves.py) · [Controls](test_surface.py) · [Counting
identities](Leaves.lean) · [v5 instruments](../../SPEC.md)

## Which records are compared?

Use the tree release with exactly one label 1 among neutral
singles of label 4. Each receiver is a leaf. For every directed
pair a,b put the marker at a. Prepare blank internal electric
links and fix the resulting exterior for this run. Different
launches may have different exteriors. All primary offers record
two singles. Each leaves the material and field unchanged.
The entire tape is retained. The transfer therefore requires
no superposition of different primary placements.

Repeat the ordered disjoint release layers on independent
copies. Stop one cohort at b's first incident comparison,
another at its second and so on. Read whether b has the marker
at that stop. Do not monitor its path. Compare the first
ordinal n(a,b) with nonzero arrival probability. The reverse
experiment starts at b. No conversion of a scheduler step
or a journal version to elapsed time enters the inference.
The replay uses layer indices only to address the chosen stops.

Label 5 is the withheld lower. It uses the same preparations,
changing only the marked stock. Neither a stationary reference
appointment for a moved stock nor an erasure of the primary
reports is part of the test.

## Why the first record works

Let q be the marker's charge in thirds. On a tree the field
when the marker is at x has magnitude |q| along the unique
path from a to x and zero elsewhere. A crossing extends or
retraces that path by one edge, proving the statement by
induction. Thus the electric term is q² d(a,x)/108. At an
active edge the two possible positions differ in price by
±q²/108. Exchanges between two neutral spectators act as
identity. With g = π/4, diagonalising the two-position
generator gives the common crossing probability

    ν² = g² + (q²/216)²
    T = (g sin(ν)/ν)².

Both T and 1−T are positive. Take the path from a to b
with successive edge appointments in slots s₁,…,s_d of
one repeating pass. Consecutive slots differ. The first
possible trajectory takes each forward edge at its first
availability. Waiting past an opportunity loses a full
pass at that edge and delays every later opportunity by
at least one pass. An excursion into a side branch must
also wait for the same edge to recur. There is a single
contributing trajectory at the earliest stop, including
a stay whenever a side edge intervenes. Hence

    n(a,b) = 1 + number of descents in s₁,…,s_d
    d(a,b) = n(a,b) + n(b,a) − 1.

Only the relative order of adjacent edges matters. The
decoder receives the directed ordinals and leaf names.

For each pair a,b recover every vertex j links along its
path by its vector of distances to all leaves k,

    Dⱼ(k) = max(d(a,k)−j, d(b,k)−d(a,b)+j).

Project k onto the path. One of the two differences equals
the distance to j and the other is no larger. Two distinct
vertices have different vectors since extending their path
to a leaf separates them. Identify equal vectors and join
successive ones. Every edge is on a leaf path. This includes
vertices with two neighbours and fixes even the number of
hidden seats. Their original addresses require a separate
registration.

At a fork on the a to b path choose any leaf c in the
third branch. Form

    Ω = n(a,b)+n(b,c)+n(c,a) − n(b,a)−n(c,b)−n(a,c).

The contributions along each branch cancel. At the fork
the three ordered comparisons in the first sum contain
either two descents or one. Two give Ω = 1 and place
the side edge between arrival and departure in cyclic
order. One gives Ω = −1 and no stay. The tree has maximum
degree three. Counting the positive turns gives r(a,b),
so the withheld first probability is

    T^d(a,b) (1−T)^r(a,b).

Reversing priorities exchanges the two directions of this
prediction. Each fork contributes one stay between them.
Even a detector that retains only the product of the
two probabilities can check T^(2d) (1−T)^B for B forks.

## What was observed in the simulations?

Start with the [preparation pins](../../preparations.json)
from `20261203-electric-seams-v1`, seed 2026120113. Use
`20261216-recorded-seam-v5` on the breadth-first trees
specified in the [protocol](PLAN.md). The tree cut, marker,
background and launch are supplied. These are replay
experiments on the deposited enrolments. The whole-sphere
sharp cohorts use other preparations.

| Level | Hidden and visible owners | Receiver addresses | Directed tests | Largest probability error |
| --- | ---: | --- | ---: | ---: |
| 1 | 21 | 2, 9, 10, 12, 20, 21, 27, 28, 66 | 72 | .00000182 |
| 2 | 19 | 12, 33, 34, 49, 50, 76, 78 | 42 | .00000201 |
| 3 | 21 | 2, 12, 76, 78, 129, 131, 193, 194, 259 | 72 | .00000260 |
| 4 | 17 | 12, 513, 514, 770, 1025, 1038 | 30 | .00000164 |

| Level | Preparation manifest SHA-256 |
| --- | --- |
| 1 | `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3` |
| 2 | `1224d7926950ec05890252f9d3f1fd155bd05520b7ec89dd8f98c8635c094594` |
| 3 | `3d219cfc680b34b9ac5a66d3b6e870b5d0a23f1e7370322791dee0dac3801135` |
| 4 | `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6` |

The [reader](leaves.py) checks the deposited archive hashes
and binds the neighbour, port and reverse tables byte for
byte to the [production inputs](../../cloud/receipts/inputs.json).
The [production manifests](../../cloud/RESULTS.md#run-manifests)
describe one sharp pass per run. They supply no repeated
tree releases in either ballot order.
Use `spheres.preparation(level, mounted=True)` with the
external manifests to verify the additional pins. The
simulation draws binomial counts at 2^36 trials per stop.
Use the Hoeffding radius √(log(2·10⁹)/(2·2^36)) plus
2·10⁻¹¹ for numerical error, less than .00001249. Across
216 pairs, two markers and eight stops the simultaneous
sampling risk is at most .000003456. The two transfer
probabilities are .499996272 and .499698076. The diameter
bound eight gives a first probability at least .49969^8
times .5^7, above twice the radius. A rate above one radius
therefore resolves the first stop on the joint confidence
event. Every recovered distance vector agrees with the
hidden guide. Reversal exchanges the measured predictions.
Dropping the electric price while preserving the swaps,
links and alphabet changes the first probability by more
than four radii on a Level 1 comparison.

## Two limits on reconstruction

On a prepared path of four links the two priority lists
in the protocol give ordinals 2 and 3 in both experiments,
and first probabilities .06234917. From end 0 to end 4
the probability on the third encounter is .38946771
under the first list and .42297328 under the second.
The counting inference fixes neither the full release
clock nor the subsequent interference.

A tree distance also fails a simple spatial test. For
four leaves form the sums of distances on the three
pairings. A cut separating one from three contributes
the same length to all sums. The two-against-two cuts
of a tree all separate the same pairing, adding twice
their length to two sums. The two largest sums are
equal, even with arbitrary positive link lengths.
Four observers measuring a Euclidean square would have
one sum √2 times either other. With relative errors
below (√2−1)/(√2+1), the largest sum stays unique.
This excludes a direct identification of these path
lengths with an accurate local Euclidean ruler on such
a square. It allows other ranging procedures and
histories. Inferring a tree from its leaves gives no
continuum dimension, stable particle identity or mass.

Run `python -m model.candidate_laws.reciprocal_seam_v5.research.surface.leaves`
and `python -m pytest -q -o consider_namespace_packages=true model/candidate_laws/reciprocal_seam_v5/research/surface`.
The Lean checks cover the scalar counting identities.
The tree argument and the inference from observer records
are informal proofs.
