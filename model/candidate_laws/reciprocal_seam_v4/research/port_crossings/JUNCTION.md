# How do the charged paths give the sign?

## Move an occupied bearing

Use the [charged links](../port_motion/ORDER.md) of each near
bank. Attach a [temporary supply](METER.md) for all tip prices.
There is one excess stock with two possible seats at each of
twelve bearings. For neighbours i and j give the crossed
home-to-tip exchanges the ordinary full gain g = π/4. The
involution T takes either seat at i to the opposite seat at j
with phase Aⱼᵢ. The reverse takes its conjugate. On the four
coupled inputs the two-count propagator of g(I−T) is T since
the two eigenvalues of T are ±1. Flip both ports within their
own seats. Thus the action is a transposition of bearings
with the link phases, identical on home and tip. Other ports
wait. The stock can have any untouched reference.

For a half turn P about an edge midpoint, pick the first edge
interchanged by P. Grow a tree from one end with one vertex per
pair {j,Pj}. The [algorithm](transport.py) visits neighbouring
orbits in breadth-first order. For each represented j walk back
to the root, across the root edge, then out along the reflected
path to Pj. Apply the adjacent transpositions in order and undo
all except the last in reverse order. Interior inputs come back
with their phases cancelled. The endpoints exchange with the
path phase and its conjugate. The six paths have lengths
1, 3, 3, 3, 5, 5. Their transpositions cost 34 two-count
exposures. No register stores which of the twelve inputs moved.

## A sign without choosing a lift

The [face calculation](../port_motion/ORDER.md) gives, on a
positively oriented triangle (i,j,k),

    Aᵢⱼ Aⱼₖ Aₖᵢ = exp(2πi · 7q/20)

for integer charge q in thirds. A proper rotation preserves the
face products. Hence the ratio of rotated and original edge
phases telescopes around every loop. This also follows by
multiplying the faces inside that loop. The operator U of the
walk has U|j⟩ = uⱼ |Pj⟩. Extending a path along i to j gives

    uⱼ = A_(Pj,Pi) uᵢ / A_(j,i).

This holds along the chosen tree, across the root edge and on
the reflected tree by reversal. Those edges span the sphere,
so the loop identity extends the equality to every edge. Thus
U commutes with the port matrix and, on all three contacts,
with the [motion generator](../port_motion/release.py).

Two such perpendicular turns P,Q commute on the bearings.
Their two implementations differ in order by a diagonal
operator commuting with a connected link matrix. It must
be scalar. The [integer check](certificate.py) determines
this scalar without computing a complex eigenvalue. Set the
exponents on a tree to zero for q = 1. On each face with one
missing edge assign the exponent making the sum 7 modulo 20.
Check all 20 faces and both orientations of all 30 edges.
Trace each address through the transpositions. The exponents
in the two orders differ by 10 modulo 20 in all 360 cases
(five frames, six orders, twelve inputs). Multiplying all
exponents by q therefore gives the relative factor (−1)ᑫ.
Changing the local gauge conjugates both operators together.

## Register a crossing

A, B and C are the ordered spokes of H. Each bank holds
at most one excess. The two stocks occupy separate banks.
At H use the identity at A and the two half turns U,V at
B,C. Let F be the product of the assigned actions on full
spokes in spoke order. For a transfer on e apply to the
travelling stock

    F(after)⁻¹ F(before) Uₑ.

This [booking](junction.py) uses the occupations available
on the three feeds and the chosen spoke. The H controller
can read their reciprocal copies. A bridge carries the
result into a vacancy with the same two-count price rule.
The instruction to order the turns is supplied. For each
crossing both directions receive the same scalar. Cancelling
the adjacent identical turns leaves only a possible reorder
of U and V when crossing B while C is full. The
[reordering proof](Reading.lean) checks the eight choices
of B and C occupancy and crossing on either active spoke,
as well as the idle spoke.

Start at A and B. In ACBACB the arrivals in order are
H,C,H,A,H,B. Only the first B crossing sees C full. In
ACBBCA both B crossings see C full. The latter path
returns both inputs to their starting banks. Hence the
former implements the transposition times (−1)ᑫ relative
to the latter, on all 24 by 24 inputs. This is an operator
statement before the bearing selection, with no restriction
on entanglement with partners. The same-axis control replaces
V by U and removes the relative sign.

The [tree argument](../flux_turns/EXCHANGE.md) concerns
closed occupation walks with balanced cut counts. The
junction test needs only the two stated paths. No spatial
continuum, autonomous transport or unconstrained exchange
rule follows from it.
