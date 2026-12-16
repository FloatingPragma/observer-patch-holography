# What changes the sign?

[Observers and prices](README.md) · [Routes](circuits.py) ·
[Record sums](records.py) · [Occupation amplitudes](pulse.py) ·
[Scalar checks](Assignment.lean)

## One and two charges

Each moving 5 uses the [three-port rule](../../joined/MEMORY.md).
Order active neighbours by address. Associate X,Y,Z
with successive ports of a two-level memory at each
holder. On an increasing contact apply the product
of the endpoint matrices times −i, in reverse its
adjoint. The neutral marker uses identity. Both marks
make the ordinary signed [electric write](../../../../../../reciprocal_seam/electric.py).
The bypass uses identity on every memory and removes the
associated scalar. The alphabet and paired routes agree.

For the flat one-charge preparation measure the normalized
cycle products on the memory bank and correct their signs
to +1. The [cycle proof](../../joined/MEMORY.md) applies
because the active graph is connected and has degree at
most three. The [binary check](../../joined/sector.py)
on 16581 holders verifies 5085 independent commuting
cycles, leaving 11496 free binary factors. The replay
tests correction with every check reversed.

Write R(a,b) for the ordered product along a path from
a to b on this sector. It is path independent since all
closed paths reduce to the prepared cycle products.
Every nonempty simple path with distinct endpoints
satisfies R(a,b)² = −I. Each of its k links squares to
−I and adjacent links anticommute. Squaring the path
also incurs k−1 interchanges. Thus R(b,a) = −R(a,b).

At a single charge site a encode the background by
R(root,a). Any charge move updates the encoding with
unit residual amplitude. At the ordered pair a,b use
R(a,b). A legal move b to c gives R(a,c) by composition.
A move a to c gives

    R(a,c) R(a,b) = −R(b,c) = R(c,b).

Use R(a,b) = −R(b,a) on the left. Hence either move
preserves the order of the two source slots.
Reordering the slots at readout
gives a minus. The same proof works when a move takes
the lower between the two arms. In increasing booking
order the map on placements is minus interchange when
order changes. A bypass gives plus interchange. The
encoding is a supplied reversible loading of the memories.
It leaves no extra source bit attached to the particle.

## Three positions

Permit one booking per position. A pulse on i,j acts
only if exactly one is occupied. Then the generator is
b(I−S) with S the involution transporting the whole
booking into the vacancy, and b = π/64. A move writes
two physical contacts per arm. The declared collective
pulse includes these paths coherently. A balanced pulse
has amplitudes t = (1−i)/2 to stay and r = (1+i)/2 to
move. A double duration exchanges with certainty.
Here the holding phases are compensated.

Start 01. Split on 02, transfer on 12, split on 01.
At 02 the alternatives have factors t² and r². At 12
both have tr. Their relative permutation is interchange.
For two prepared placement columns x,y write
f = |⟨x,y⟩|² and let χ be the sign for changing order.
The difference P(02)−P(12) is −χ f. A common relay for
each arm makes the charge writes of the interfering
histories coincide for identical sharp placements.
For example, the indirect route 02,10 followed by
the inverse of 12 visits ports 0,2,1,0,2,1.
The hub sees three different Pauli matrices twice
in cyclic order on an exchange loop, giving −I
independently of its initial memory. Adding a phase π
when 12 is occupied during the middle pulse reverses
this reading without changing any one-charge test.

## Four positions

Split simultaneously on 03 and 12, then on 01 and 23.
The 01 and 23 histories after the first layer stay in
those respective outcomes and each has probability 1/4.
Any diagonal phase there drops out. The other histories
start the second layer at 02 and 13. For a common final
occupation their relative path closes a loop. The
single-charge test splits at 03, transfers fully on
01 and 23, and mixes on 12. Let V = P(2)−P(1) from
initial 0. This measures the real overlap of the two
histories including scalar phases and the retained
field. At identical sharp inputs and with the same
loop overlap, each of 02 and 13 has probability
(1−χ V)/8. Each of 03 and 12 has (1+χ V)/8. Thus

    2 [P(02)+P(13)−P(03)−P(12)] = −χ V.

For example, to reach 02 one history moves 1 to 2.
The other moves 0 to 3, 3 to 2 and 1 to 0. The direct
amplitude has factor tr t² and the second tr r².
Closing with the inverse direct path gives, in time
order, 03,32,10,21. One traversal by a single lower
uses 03,32,21,10. The last two paths share one
endpoint and anticommute in the memory rule. The
[route calculation](circuits.py) checks this relative
sign as a Pauli word even outside the prepared sector.
All 32584 arm circuits have the same electric increments
in these two closed comparisons. An arbitrary scalar
phase on one side changes the single and double readings
together. The [tests](test_assignment.py) vary that phase
and the blocked phase. In the compensated flat sector
V = 1. For arbitrary placement columns in that sector
replace V by f in the four-position score.

This eliminates a phase confined to a doubly occupied
command and tests the common one-charge calibration.
A device sensing the remote occupation during an
unblocked hop can imitate an exchange sign. Distinguishing
such a device requires a locality premise or a separate
control. The comparison with the full electric price
in the [table](README.md) solves the layers directly.
It does not assume the flat formula in an interacting hold.

## What happens to the electric record?

The minimum-field preparation with reversible adjustment
erases transverse current differences by construction.
An independent [path sum](records.py) retains the writes
instead. Keep the holding phases compensated. On each
arm the two four-position alternatives differ by a
circulation w with squared norm six in units of a whole
charge. A sharp initial flux therefore gives V = 0.
The two histories end in distinguishable electric records,
even without a detector reading that record.

Add to the initial minimum field an equal coherent sum
of shifts kw for k = −4 through 4. In either experiment
the two final sets of shifts coincide in eight of nine
terms. The minimum flow is perpendicular to w since it
is a gradient. Each extreme shift costs 4² × 6/12 = 8,
and the mean addition is 10/3. At most eight unit writes
occur in a history. The squared norm bound
(√2.4 + √8 + 8/√12)² < 45 applies to the centered
electric bill throughout. A reserve of 64 above bases
covers that bill, both held conjugates and the active
hopping. The coherent circulation and compensation of
its phases are apparatus inputs. The compensator
retains no intermediate work record distinguishing
histories that end in the same electric record.

Compute the history sum on the first circuit on each
arm. Group only equal final electric records. Trace
each local two by two matrix product against the
normalized projector on the positive loop sign. A
nontrivial loop word W has trace zero, so this amounts
to the normalized trace against I+W. Only the identity
and that loop occur as relative memory products. The
single-charge reading is 8/9 in both constructions.
The two-charge score is +4/9 with memories and −4/9
without. Leaving the loop memory maximally mixed in
the coupled experiment or retaining the path as a
classical record destroys this contrast. Three positions
give +1 and −1 even with sharp flux. The independent
calculation on small graphs varies the circulation
width and the order of the ports.
