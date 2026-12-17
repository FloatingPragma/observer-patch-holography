# Two equal balls on the measured forks

**2b · Shared ranges.** In all 249 neutral-on-vacancy forks the four
homes in order C,A,B,D are exactly at successive distances 3,2,1,0
from D in shortest enrolled contacts. The midpoints of B–D and A–C
give congruent open balls of radius one on these samples. Each ball
contains its two named homes. Even an unseen home cannot enter either
ball under the contact ruler.

A stronger test uses the [four World charts](../../../../../openwave/world/README.md).
Exactly **86 forks** admit all six contact distances as straight spatial
distances in every chart, with one common calibration for all 86. This
includes **84 forks held out** from the calibration. The opening
observations alone select them. Two of the held forks also have D as a
one-contact leaf, allowing the entire interior to be selected about an
actual home.

[Named roster](forks.csv) · [Exact counts and witnesses](results.json)
· [Calculation](balls.py) · [Independent checks](test_balls.py)

## Contact theorem and a held comparison

Use the [matched v5 forks](../relay/PLAN.md) and
[verified public comparison records](../relay/examples.npz) from job
20261216-v5-r13952-02, seed 2026120202, shot 0,
[Level 202 manifest](../../../../../cloud/receipts/level202-r13952/manifest.json)
SHA-256 `e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`.
Of 482 disjoint forks select the 249 with B's own incoming load zero
at A–B. All subsequent geometry uses the local enrolments, opening
reports and names. No terminal answer enters the geometry.

Write tₒ(X) for the version at which receiver o first accepts X.
By the [first-receipt theorem and contact ruler](../../../../../openwave/world/RULER.md),
a received report at each end gives
|tₒ(X)−tₒ(Y)| ≤ d(X,Y), where d is the shortest enrolled walk.
The three two-ended comparisons C–A, A–B, B–D supply upper bounds.
For C to D the lower bound reaches three in seven journals on 87 forks,
four journals on 28, three on 27 and none on 107.

Open the local contact lists separately. No nonconsecutive pair has a
direct enrolled edge. C and D have no common active neighbour, so even
a path leaving the four cannot shorten the three. No consecutive pair
has a common active neighbour either. The extract suppresses names
outside a block of the joined archive. For each tested pair at least
one active list is complete, and a neighbour named there would also be
named in the other list if shared. The second check merges even the
unresolved neighbours on each fork and recomputes shortest walks.
The counts are exact. No contact is assigned an elapsed duration.

**Ball consequence.** In the graph with unit edges, or in any geodesic
realization preserving these ranges, put M halfway from B to D. Then
B and D are at 1/2. A and C are at 3/2 and 5/2 by the two triangle
inequalities. For any other home X at least one of B,D is at least
two steps away, since they have no common neighbour. Hence X lies at
least 3/2 from M under that same ruler. Reversing the path gives the
other ball. The centres are exactly two apart, so the open unit balls
are disjoint. Any centre radius strictly between 1/2 and 3/2 selects
the same two homes. For a proper-space extension to *all* homes this
exterior lower bound needs the corresponding metric separation. The
World test below concerns the four named homes per fork.

The interior classification at fixed radius one survives a fractional
range error δ below 1/5 on the unit link and the exterior two-step
lower bounds. The fitted midpoint then lies within (1+δ)/2 of each
interior home and at least 2(1−δ)−(1+δ)/2 from every exterior one.
This estimates membership only.

## A common straight-distance calibration

Order the four charts by the [two lifts](../../../receivers/glue.py),
ordinary then wide, and within each by the [two axes](../../../../../openwave/world/frames.py).
The replay inverts all 28 views. Changing receiver translates the
displayed triples, preserving their differences. The charts use the
seven recorded versions and the stated ingress rule.

Use just observer 0 (1597151118) and receiver 1565594273 for a screen.
Keep a fork if the **signed** difference t(D)−t(C) is +3 for both or
−3 for both. There are 48 positive and 38 negative. In each case all
five remaining receivers report the same signed difference, and all
seven report the two intermediate steps with that sign. This is an
arithmetic check on existing data, with no independent-sample claim.

For any positive definite constant spatial metric, equal step lengths
and total distance three force the three step vectors to coincide by
equality in the triangle inequality. The counts with three equal nonzero
steps in the four charts are 86,87,87,87. Their intersection is exactly
the signed screen. The remaining all-seven case, A,B,C,D at
1601099535, 1601099533, 1601099532, 1601099530, has opposite endpoint
signs at the two receivers. The first chart puts all four at one
position. No change of positive quadratic ruler can restore that distance.

**Calibration independent of the terminal outcomes.** From nonleaf D
sites choose the first three linearly independent B→D displacements in
the wide first-axis chart in archive order, rows 1,4,75 of the zero-based
roster. Measure these same three vectors in the wide second-axis chart.
The two row matrices are

~~~text
 2  2  2      2  3  2
−2 −1 −2     −2 −2 −2
 2  1  1      2  2  1
~~~

Both determinants are −2. Express steps of either lift in the corresponding
axis basis. Give the basis vectors unit length, leaving their angles free.
On the 86 selected paths every step is a signed basis vector, with all
three steps identical in each chart. Thus the condition is sufficient
for all six distances, for every positive definite unit-diagonal Gram
matrix. Only two selected forks supplied basis vectors. In the other 84
the wide charts use the three directions 39,20,25 times. The ordinary
charts use them 59,0,25 times. The compared profiles agree on the line
geometry of the individual forks. Their joint transverse rank depends on
the lift.

**Two held examples.** Exactly 12 of the 249 have D enrolled only with
B. On those forks a ball of radius 3/2 *centred at D* also excludes
every other home in the full contact metric. These two pass all four
charts as well.

| Row | A | B | C | D |
|---:|---:|---:|---:|---:|
| 17 | 1429867984 | 1429867987 | 1429867856 | 1429867986 |
| 120 | 1542428622 | 1542428610 | 1542428617 | 1542428433 |

The midpoint ball is the symmetric choice for a radial interior kernel.
In that ball B and D receive equal weight and A,C are outside. A ball
centred at D gives different radii to B and D.

## How much transverse geometry survives?

Keep the chosen basis convention and demand the same positive definite
Gram matrix on the four coordinate systems. Write x,y,z for its
off-diagonal entries 12,13,23. Test the 747 individual links, including
the failures of the signed screen. The [full length table](results.json)
specifies squared length by its constant and coefficients of x,y,z.

* 640 links have unit length independently of angles.
* 86 vanish in at least one chart. Seven more force 5−4y=1, impossible
  with a positive definite Gram matrix.
* The other 14 give 2−2y=1 and 6+4x−4y−2z=1. The first, B–D at row 79,
  fixes y=1/2 and z=3/2+2x. The other 13 independently repeat those
  forms.

Thus the maximum in this class is **654 of 747** links. The determinant
is −3(x+1)(x+1/2), so every −1 < x < −1/2 attains the maximum and
gives 183 forks with all three link lengths correct. The determinant
ranges over (0,3/16], leaving the volume of a unit reference
parallelepiped undetermined. The replay uses the maximum at x=−3/4.
A restoration of unit link lengths alone need not restore the endpoint
ranges.

**2a → 2b · Scope.** In Euclidean three-space the sampled lines admit
ordinary round balls and the two interiors are isometric. The contact
comparisons do not determine the metric away from those lines, a proper
length per contact, a volume density or a proper boundary response.
All computed memberships and calibrated lengths stay fixed across the
four sharp terminal alternatives in a fork. To tie a source response to
proper geometry requires an additional observation sensitive to the
alternative on that preparation.

## Replay

From the repository root with NumPy and pytest installed, run

~~~sh
m=model.candidate_laws.reciprocal_seam_v5.research.holography.common.settled.transverse
python3 -B -W error -m "$m.balls"
python3 -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_balls"
~~~
