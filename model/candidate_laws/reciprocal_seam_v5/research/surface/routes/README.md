# Can first reports also locate a moving charge?

**On eight names, a common norm needs exactly five
coordinates to preserve both the first reports and a
linear reading of the three signed transfer counts.**
The count-only [four-coordinate result](../../holography/receivers/README.md)
stands. Its spatial quotient cannot simply be calibrated as
these three transfers. This tests a proposed identification
of two readers. Neither dimension is a measurement of the
number of dimensions of physical space.

[Plan](PLAN.md) · [Local comparisons](chart.py) ·
[Dimension test](lift.py) · [Scalar proofs](Routes.lean) ·
[Tests](test_routes.py)

An [additional charged reader](PULSE.md) recovers the
three signed counts independently by electrical work and
by arrival tallies. The [paired depth test](DEPTH.md)
determines which responses require a joint report.
It gives a bound on treating a pair of surface marks
as a compact body that moves in depth.

On [two moving marks](MOTION.md), independent
releases lose about 68.7% of the paired readings for
an attempted change of section. A shared coherent
control restores the comparison. The repeated array
admits isotropic kinetic moments through degree four
with extra moves. Only 98 registered sites support
the full set of moves and none does so for two steps.

## What did the observers record?

Use v5 Level 202 run `20261216-v5-r13952-02`, radius
13,952 with 96 halo rings, seed 2026120202, shot 0.
The [manifest](../../../cloud/receipts/level202-r13952/manifest.json)
SHA-256 is
`e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`.
The [seven exchanges](../../holography/receivers/stream.py)
give the first productive local version for each named
origin. C is observer 0. Its first home record is its own
origin. Match these records by name. Use also the first
[witness X](../../holography/receivers/four.json), checked
against the digest of the joined reports. X is an issuer.
No eighth receiver journal is assumed. The comparisons
with X are the seven receivers' reports of X.

| Name | Offset | First at C | Signed transfers in C's order |
|---|---:|---:|---|
| C | 1597151118 | 0 | (0,0,0) |
| a | 1597151106 | 1 | (1,0,0) |
| b | 1597151119 | 1 | (0,1,0) |
| c | 1597151113 | 1 | (0,0,1) |
| B | 1565594273 | 3728 | (−996,1862,−866) |
| m = B⁻ | 1565594284 | 3727 | (−995,1862,−866) |
| B⁺ | 1565594275 | 3729 | (−996,1863,−866) |
| X | 1426063360 | 9131 | (1155,3407,−4561) |

The last column is a **forecast** from the contact
calibration below. The archive has no distant charged
delivery in this experiment. By the [home journal
rule](../../../SPEC.md#instruments), a report first
available at count d has a path of d enrolled contacts.
Induct from each home. An unseen report first received
from a peer uses that peer's previous count. Conversely
a shortest path delivers by that count. Duplicate
priority changes the supplier among tied paths.
A version therefore bounds the number of transfers
on a shortest route. It gives no elapsed time.

## How to compare the directions

Give C three counters in local slot order, positive sign
and shift zero. On leaving by slot s record the current
sign on axis (s + shift) mod 3. Compare s with the
incoming slot t at the next owner. Add s − t to the
shift modulo three and reverse the sign. Keep all other
counters. This needs the two slot reports at each
traversed edge. A journal of first versions alone does
not supply them. The following finite theorem makes a
route-independent prediction from the calibrated wiring.

Take one ancestor triangle with k remaining subdivisions.
Read the [native child rule](../../../../../experiments/mamenas_visser_formation/geometry.py)
with the [coupled construction](../../../../reciprocal_seam/coupled/geometry.py).
Use a three-vector q, sign p and shift r starting at
(0,+1,0). Put Uᵢ = 3eᵢ − (1,1,1). For each corner
digit j replace q by 2q − p Uᵢ where i = r+j+1 mod 3.
For the middle digit 3 replace q by 2q and negate p.
In either case add min(j,2) to r modulo three.
The numeric differences of addresses play no role.

On any interior edge from (A,s) to (D,t), the two
indices i = r_A+s = r_D+t agree modulo three. Signs
are opposite and q_D − q_A = p_A Uᵢ.

* A corner j meets the middle on slots 1 and j+2.
  Direct substitution gives the identity.
* Across a parent edge through slots j and h, corner
  j uses slot 0 to reach corner h+1 on slot 2. Corner
  j+1 uses slot 2 to reach corner h on slot 0. In
  each case both slot indices agree with the parent
  axis. The corner corrections use the two other
  axes. Their sum is −Uᵢ. Thus one copy of the
  doubled parent difference remains.
* On an outer slot of the depth-k triangle the
  corresponding q component is 2ᵏ−1. Indeed, the
  outer descendants always choose corners, retain
  positive sign and add one on the inherited axis
  after doubling. All components lie between
  −2(2ᵏ−1) and 2ᵏ−1. For the upper bound also track
  the negative sign. Its upper limit is 2ᵏ−2, first
  attained at the middle child and preserved by
  doubling and adding at most two. The component
  sum stays zero.

For a start A and end D define h = (1−p_A p_D)/2.
The tally on local axis s is

    nₛ = [p_A (q_D − q_A) on axis r_A+s, plus h] / 3.

Each edge increments precisely the marked component.
The sign and shift also agree after each contact, so
the formula holds on every interior route, including
returns. In the C frame subtract endpoint tallies for
any subjourney. The three totals sum to 0 or 1 from C.
Three independent *first steps* thus leave just two
planes of *endpoints*. At radius R in contact counts
there are at most 2(2R+1)² different tallies.

The [geometry file](../../../../reciprocal_seam_v4/openwave/slice202/receipts/level202-r13952/material/geometry.json)
has the exact v5 manifest digest
`907a0853d3524820e770b25f4340f8a62518508d508ce5b91b5a8f3c7367c2a6`.
Add its address base to each offset. The eight names
share an ancestor with k = 17 digits left. The smallest
margin to an outer component is 49,152. A step changes
a component by at most two. Even 13,952 steps from
any anchor cannot reach an exit. The proof makes no
global assignment across triangle boundaries.

### Checks with independent contacts

* On the [four whole preparations](../README.md#what-was-observed-in-the-simulations)
  the independent neighbour recurrence matches 120,
  720, 3,360 and 14,400 directed internal contacts.
  It places 120, 240, 480 and 960 outgoing slots
  respectively. A separate complete depth-six
  triangle has 4,096 different q values and 192 exits.
* In the [v5 central records](../../../cloud/receipts/level202-r13952/catalogue/central.json)
  with SHA-256
  `7ab257139a326d23012a7b8a96458d09ebfa4bfb096f085501513b041b12b696`,
  C's three contacts give local mouths (10,3,1) and
  reciprocal mouths (8,0,2). Alternating these two
  triples predicts the mouths at all 18 remaining
  comparisons, including four declines. Check charge
  balance on the 17 attended edges. The port rule
  has only been checked on this sample and the
  separate cut below.
* On [another Level 202 cut](DEPTH.md#registered-pairs)
  the formula matches 16,608 parities, 21,670 links
  in both directions and the 1,177 signed leg reports.
  The two preparations share the address calibration.
  No v4 material reading is assigned to v5.

## Why one extra number fails

Suppose a single real norm measures the 28 first-report
differences and one common linear map recovers n on
these eight points. Any invertible linear change of
units can be undone first. Translate C to zero and
use point names for vectors. The map has rank three
from a,b,c. In at most four dimensions its kernel
has dimension at most one.

Take a linear functional f of dual norm one attaining
the norm at B. Such a support exists by extending it
from the span of B. The norm of B is 3728. Its distances
to a,b,c are 3727 and each has norm one. Thus f gives
one on all three. Also f(m) = 3727 since m is a unit
from B and has norm 3727. Two kernel vectors are

    u = B − m + a
    v = m + 995a − 1862b + 866c.

They have f values 2 and 3726. Hence v = 1863u and

    m = 868a + 1862b − 866c + 1863(B−m).

A support at X−b gives 9132 there. Since X has norm
9131 and b has norm one, it reads 9131 on X and −1
on b. Its reading on m is at most 868−1862+866+1863
= 1735. This forces the X to m comparison to be at
least **7396**. Independently, apply the triangle
inequality to

    1862(X−b) = (X−m) + 1861X + 868a − 866c + 1863(B−m).

The code masks the tested comparison when producing
the bound. Ordinary triangles alone allow 7394 to
7396. **m recorded 7394** for X. This is a retrospective
algebraic exclusion on published data. The selection
of X and the fit have no claim to prospective testing.

Five suffice here. Append the distances to C and to X,
subtracting the C value from both columns. For a
difference (n,r,s) use the maximum of |r|, |s| and
the spread of {0,n₀,n₁,n₂}. This is a norm since it
is a maximum of absolute linear forms that separate
points. Direct evaluation in two equivalent forms
returns all 28 entries. No upper bound of five for
the entire archive follows. Nonlinear readers, a
separate transport clock and different calibrations
remain possible.

## Replay

From the repository root with the model test requirements
run the following commands. The tests use the deposited
extracts. Rebuilding the joins requires the original journals.

    python -B -m model.candidate_laws.reciprocal_seam_v5.research.surface.routes.chart
    python -B -m model.candidate_laws.reciprocal_seam_v5.research.surface.routes.lift
    python -B -m model.candidate_laws.reciprocal_seam_v5.research.surface.routes.pulse
    python -B -m model.candidate_laws.reciprocal_seam_v5.research.surface.routes.paired
    python -B -m pytest -q model/candidate_laws/reciprocal_seam_v5/research/surface/routes
    lean -DwarningAsError=true model/candidate_laws/reciprocal_seam_v5/research/surface/routes/Routes.lean

The Lean file checks the scalar induction steps, support
inequalities, inversion and rectangle bound. The graph
induction, kernel argument, statistics and interpretation
of the experimental records are given here and in the two
instrument descriptions.
