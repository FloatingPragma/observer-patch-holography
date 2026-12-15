# When do observer comparisons select three directions and one scale?

**One odd detector and two booked contacts suffice.** Compare two
launches by asking whether the second has at least as many clicks
in expectation at every setting. This order has a cone with one
scalar and three independent directional components. A specific
choice of reference and of which event counts as a click gives
this result. A clock interpretation of the scalar is open.
The [three-home return monitor](monitored.md) gives the same order
without staging the contacts.

[Six homes and launches](README.md) · [Full sector replay](directions.py)
· [Controls](test_directions.py) · [Why the clock matters](front.md)

## 2a · What the observers can do

On the same six Level 202 homes at fields 0 and −1 use fresh copies
of the three-slot preparation. The reference s has equal coherent
vacancy amplitude on 0,2,3. Keep the two outcomes of every trial.
A click means the odd result of the full 02 exchange. Run this
comparison **before** the delivery booking, on separate copies.

Allow two [isolated v4 contacts](../../../SPEC.md#the-local-comparison)
in any finite order. Contact a uses 02. For b, stage slot 2 at 5
by booked full exchanges 24 and 45, use 35, then reverse both
staging exchanges. Include the electric writes and leave no
intermediate label record. The moving slot and its partner both
have charge zero when the isolated contact acts. The field phase is
common across the three alternatives. The staging restores all
bystanders and fields. These controls are supplied, including the
full swaps through charged homes. The free A B schedule alone
does not implement them.

Let Q have columns (1,−1,0)/√2 and (1,1,−2)/√6. On the slots each
turn has form I−(1+i)P, apart from the common phase. P projects on
the normalized difference of its two slots. Both turns fix s up
to phase. Home 0 and home 2 can therefore check the reference at
every setting. Its click rate is zero.

## 1 · Which information does this select?

Consider any single-copy click with fixed apparatus represented on
the launch slots by an effect 0 ≤ E ≤ I. If s†Es=0 then √E s=0,
so E=Q(Q†EQ)Q†. Conversely every such compressed effect vanishes
on s. Thus K=Q†ρQ suffices for **all** such click rates. If the
reference rate is at most δ, discarding the other entries of E
changes a normalized mean by at most δ+√δ. Indeed the diagonal
term on s costs δ, and ‖Q†Es‖² ≤ s†E²s ≤ δ bounds the off-diagonal
block operator norm squared.

Write K=(m I+r·σ)/2 in the usual Pauli basis. For a terminal odd
test after turns the click probability is

    p(n) = (m+n·r)/2,     |n|=1.

Here n labels a reader setting. The empty sequence, b, ab and bb
in chronological order give the following four n.

| Sequence | x | y | z |
|---|---:|---:|---:|
| Empty | 0 | 0 | 1 |
| b | √3/4 | −√3/2 | 1/4 |
| ab | −√3/2 | −√3/4 | 1/4 |
| bb | √3/2 | 0 | −1/2 |

The four rows (1,n) have determinant 27/16. These four yes rates
determine K. They also show that agreement of every click rate
requires equal K. All four real parameters vary independently
in the interior |r|<m<1, by preparing QKQ†+(1−m)ss†. In particular
a two-dimensional set of detector directions can read a scalar
and all three components of a vector. At fixed m the allowed r
fill a ball. Its identification with a physical region would
require independent translations and a volume calibration.

### Why the rotations cover the sphere

The two difference projectors on the plane have squared overlap
1/4. Their rotation axes therefore have dot product −1/2. Each
turn acts on the sphere as a quarter turn. After removing the
scalar phase on the plane the product has half-trace

    cos²(π/4) − (−1/2) sin²(π/4) = 3/4.

Its rotation angle is incommensurate with a full turn. Otherwise
twice this cosine, 3/2, would be a rational algebraic integer
as the sum of a root of unity and its inverse. Powers are dense
on the circle of rotations about the product axis. For example
the pigeonhole principle gives nonzero steps modulo a turn as
small as desired, and their multiples fill any prescribed mesh.

The two quarter turns do not commute. The product axis cannot be
the first axis since the product would then commute with the first
turn. Conjugate the circle by that turn to obtain a second circle
with nonparallel axis. Inverses are available as three turns.
Rotating the second axis a quarter turn about the first circle's
axis gives a third independent axis. Products of rotations about
these three axes have invertible differential at zero, so the
closure contains a neighborhood of the identity. Subdivide any
rotation into small ones to obtain the whole rotation group.
Consequently the finite words test a dense set of directions.

### Which order follows?

Write Δ for second preparation minus first. Continuity and minimization
over n give

    every click difference ≥ 0   ⇔   Δm ≥ |Δr|   ⇔   ΔK ≥ 0.

The boundary has −(Δm)²+|Δr|²=−4 det ΔK=0. This gives the
[quadratic sign comparison](../../row_28/ten_rays.md) an operational
origin in the chosen order. It uses no relative weighting of the
angular tests. Counting both yes and no as events required to
increase would force equality. Allowing clicks on the reference
also changes the question. For example an effect on s reads 1−m.

The [two preparations with different first responses](front.md)
have identical K. Every setting here gives equal means on them,
including arbitrarily long sequences. The joint vacancy test in
the delivery instrument can see a difference. Thus this cone alone
cannot order signal arrivals in the full experiment.

## How close do finite sequences come?

The 2,047 words of length at most ten give 259 distinct directions.
Represent n by (√3 x,√3 y,z) with common denominator 4¹⁰ in x,y,z.
Prepending a maps the triple to (y,−x,z). Prepending b maps it to

    (3x+z−2y, 2x−2z, 3x+z+6y)/4.

The integer replay gives the following bound. For every unit u
one of the 259 directions satisfies n·u ≥ .955. On the six faces
of the cube of half-width 32 test every integer grid point g.
With √3 replaced by 1.732, the best dot product with g is positive
and at least .962 |g| by integer squaring. The replacement costs
less than .0001 after normalization. Project u onto the cube.
Rounding the two free coordinates moves the point by at most
1/√2, so the sine of the angular change is at most 1/(32√2).
The cosine is positive. The dot product back at u is at least

    .9619 (1−1/2048) − √(1−.9619²)/√2048 > .955.

Thus nonnegative differences at those settings imply
Δm ≥ .955 |Δr|, taking u opposite Δr. For measured nonnegative
differences with error ε per individual rate subtract 4ε from
the right side. A separate convex hull check gives an inradius
between .963 and .964.

### A finite mistake with a measurable reversal

Use (m,r)=(.5,0) and change it by .2 times (.98,−u) with
u=(−3,4,−1)/√26. These settings were designed from the angular
search. The least increase through ten turns exceeds .00156.
The eleven-turn sequence `babababaaab` gives a decrease greater
than .00198. The finite comparison would have accepted an order
that the extra reading excludes.

Both fields reproduce the reversal and agree on the [matched
timing pair](front.md) at every tested setting. The full 60-word
calculation retains the electric term and only reads the final
02 sign. Use stream (4077605815, |f|, 3) and the [same bounds](depth.md).
The 2,080 extra totals bring the joint count to 21,650. This
tests a designed counterexample under synthetic sampling.

Double the exchange gain to π/2 without changing the links,
stock or electric term. The turns become full swaps up to phase.
Only the three real difference projectors occur. They cannot
distinguish the conjugate preparations Q(1,±i)/√2. The nominal
readers separate their rates by over .95 at one setting.

**2b · Physical interpretation.** The two-dimensional set here is
the set of limiting detector orientations. Identifying that set
with directions on a physical screen, m with a clock coordinate
and the ball with a proper volume requires additional experiments.
The [field calibration](../../row_28/affine_patch.md) and
[clock comparison](../../row_27/clock_transfer.md) state separate
predictions. The cone entails neither of those physical premises.

~~~sh
python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_02.recorded_transfer.directions --raw
~~~
