# How much of the payment belongs to the field?

**At the far endpoints the original route costs 1.416667
and a separately prepared minimum costs .206849.** A sharp
local transfer leaves a measurable excess relative to the
next minimum. Its size follows from the response of the
other links to a unit test current.

[Source and wiring](README.md) · [Integer test](separation.py) ·
[Scalar proof](Separation.lean) · [Field calculation](loops.py) ·
[Transfer](recoil.py) · [Checks](test_loops.py) ·
[Loop design](LOOP_PLAN.md) · [Transfer design](RECOIL_PLAN.md)

## Why the empty preparation confines this pair

On the [zero background](BLANK_PLAN.md) start with all
electric readings zero. Create the lower and its dual.
During separation admit only changes by multiples of three
thirds and no other charges. At every stop let the holders
compare the two ends of each occupied link. Write F for
one oriented copy, with outward sum −3 at the lower, +3 at
the partner and zero elsewhere.

On a separate bank pass a marker by successive neighbour
handoffs. Count the minimum number h of handoffs from the
lower address to each holder, keeping the permitted links
fixed. This is a graph calibration. A handoff can require
waiting, so h gives neither a clock duration nor a metric
distance in a reconstructed volume.

Every allowed link a→b satisfies |h(a)−h(b)| ≤ 1 and
F = 3n with n integral. Thus

    Σ F² ≥ 3 Σ F [h(a)−h(b)] = 9 h(partner).

The first step is the [finite sum inequality](Separation.lean).
Grouping by holder and applying the measured outward sums
gives the second. It holds record by record and therefore in
expectation for a superposition on these records. The field
price alone is at least h/12 in radians per count. Exchange
has nonnegative price. Allowing unit rather than triple
changes weakens the bound to h/36. Additional sources or a
different background require a different comparison.

Every one of the 60 sharp placements saturates the stronger
bound on the two enrolled arms and their connector.
The full registered graph shortens 56 of those distances.
For 1237 and 1188 the booked path has 17 links and the
shortest connection has nine. A larger graph can give
shortcuts even at unchanged local link prices.

## A continuous field control on the same contacts

Use the [joint proposal](../../../../openwave/joint_field/ACTION.md)
and its [minimum-square preparation](../../../../openwave/joint_field/sphere_input.py)
on the Level 4 chart. There are 5113 holders, 6789 seams and
1678 faces. The experiment concerns displacements relative
to a common blank. Identical fluctuations cancel when
comparing quadratic means under equal covariance. This
comparison changes the field model. The registered integer
reader still has its own result.

Write D for the seam-by-holder matrix of potential differences,
C for the signed seam-by-face matrix, and T for the sharp
route. Remove one redundant column from each. A face change
retains the measured source because DᵀC = 0. For every
potential v and circulation c, the minimum square cost at
this source lies between

    2(T · Dv) − ‖Dv‖²    and    ‖T−Cc‖².

The difference is exactly ‖T−Cc−Dv‖². The same potential
bound applies to every field with divergence DᵀT. Round both
candidate witnesses to multiples of 2⁻²⁷ and evaluate the
bounds with integer sums. The sparse solves choose witnesses.
The inequalities use only their checked differences and
squares. After division by 108 the largest width is below
2 × 10⁻¹⁵.

| Lower | Dual | Minimum electric bill |
| ---: | ---: | ---: |
| 1207 | 1197 | .11970250 |
| 1207 | 1188 | .16927716 |
| 1237 | 1197 | .16775943 |
| 1237 | 1188 | .20684872 |

Subtract the two off-diagonal bills from the two diagonal
bills. Every assignment of independent prices at the two
endpoints cancels. The measured difference lies between
−.01048538 and −.01048536. Consequently one of the four
bills must miss any additive fit by at least .00262134.
All 45 neighbouring rectangles also exclude zero. At fixed
other endpoint, moving the lower changes its charge vector
by +3 at the old location and −3 at the new. Expanding the
quadratic minimum shows that the mixed difference equals
6/108 times the change of voltage along the first arm as
the other endpoint moves. The two feasible field copies
give −.01048537 by that separate sum.

## Why waiting does not prepare that minimum

Disable exchange and use the [two inherited field steps](../../../../openwave/joint_field/ACTION.md).
Let p be the face flux divided by the square root of the
area and B = C A⁻¹ᐟ²/3, using **all** face columns. The
displacements obey p′ = p−BᵀE and E′ = E+Bp′. The comparison

    (‖E‖² + p · p′)/108 = (E · E′ + ‖p′‖²)/108

is unchanged on the next visit by the [two shear identities](Separation.lean).
Here E and p are the differences of means from the held
blank. The cross product uses successive means from separate
copies. This is a conserved free comparison. It does not
price an arbitrary change of matching.

At 1237 and 1188 both preparations start with zero face
flux. The sharp release has electric bill 1.416667 at
release, .392657 after one visit and .842831 at visit 64.
Its conserved comparison remains 1.416667. The prepared
minimum retains .206849. A free wait cannot map the first
record to the second with the same final flux. Removing
a displacement requires accounting for the controller.

## What one ordinary link writes

For a prepared minimum let P project onto the potential
differences. Hold the other endpoint fixed and give the
chosen seam e its full local write of magnitude three.
The next minimum changes by ±3Pe. The residual is
±3(I−P)e and is orthogonal to that minimum. Hence

    excess = 9 (1−Rₑ)/108,    Rₑ = eᵀPe.

A unit test current between the endpoints gives voltage
Rₑ across that link. Independently, the complement is the
face projector C(CᵀC)⁻¹Cᵀ with one redundant column removed.
The two spaces are orthogonal. Their computed ranks sum to
6789. The 263 bridges have zero excess. The sum of the
complementary weights over all seams is the face rank 1677.

Across the 14 arm links the forecast ranges from .02037956
to .02704967. Moving the other endpoint changes the local
field, yet all 208 forward and reverse excesses agree with
the voltage forecast within 4 × 10⁻¹⁰. The feasible starting
fields differ from the minima by at most √δ in norm, where
δ is the largest certified square-cost width before division
by 108. Thus the rounding contribution to a comparison is
bounded by (6√δ+2δ)/108, below 2 × 10⁻⁸.

The local transfer is a specified sharp translation of the
source with its electric copy. An exchange in a freely evolving
superposition also has interference terms. Replacing it by a
fresh global minimum after every move would discard precisely
the contribution measured here.

The [delayed response](PULSE.md) recovers the same voltage
and transfer correction from the receiving link's own field
reports after one local move.
