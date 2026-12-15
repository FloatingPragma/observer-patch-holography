# What fixes the sign at the two receivers?

[Experiment](README.md) · [Local commands](fork.py) ·
[Direction calculation](../lift/PROOF.md) · [Formal identities](Interchange.lean)

## A local rule for a continuous field

The [integer crossing experiment](../../../flux_turns/EXCHANGE.md)
stores earlier crossings in electric readings. The
continuous oscillators here leave those readings free
to fluctuate. Taking their parity would require a new
instrument. Instead give each enrolled holder a two-state
memory with zero intrinsic price. At most three enrolled
ports meet. Assign distinct axes of an orthonormal analyzer
frame to those ports in increasing peer order. The
[construction](DIRECTIONS.md) takes two measured lines at
the hub, builds a normal and completes the triad. Repeating
the same frame at
different holders is unnecessary. The choice of axes
for the memory is an additional design decision.

On moving one charge across a vacancy, carry the
two-state label by the [link operation](../lift/PROOF.md)
and write the full electric increment. At each end of
the link act on the resident memory by the Pauli matrix
for its port. These two factors together can be implemented
by opposite half turns on the two memories. All actions
on disjoint registers commute. Use the inverse on reversal.
Leave two vacant or two occupied sites alone. This makes
the complete exchange a Hermitian involution T. The
generator for that link is g(I−T), with g = π/4. The
comparison law keeps the labels, electric response,
ports, assignments of occupied sites and rates. It uses
the same memory axis for every port.

Write Kₑ for the product on the endpoint memories.
It squares to one. Different edges sharing an endpoint
anticommute because their axes are perpendicular at that
holder. Disjoint edges commute. With parallel axes all
K commute. With the original active contact alone, the
map acting as identity at the root and as the link
transport times K at the tip conjugates the scalar
generator tensored with identity to the new generator.
This preserves all prices and all position or field
records on that contact under the transported preparation.
A label analyzer at the tip is rotated by the carried
link action. The prepared joint line may be entangled
with the resident memories.

## Which paths lose their memory?

Consider any vacancy-hopping word of identical charges
on a simple graph which traverses each edge equally
often in the two directions. Its product on the resident
memories is exactly the parity of the induced permutation
times identity. Here is a proof independent of the field
basis.

Order the holders for bookkeeping. Let γᵢ toggle occupancy
at i and give a minus sign for each earlier occupied
holder. It squares to identity. For two distinct holders
one toggle changes the earlier count of the other, so
the toggles anticommute. On a legal move from i to j the
product γⱼγᵢ contributes one minus sign per occupied
holder strictly between them. The product of these signs
is the sign of reordering the transported inputs. The
toggles enter only this proof.

Products for reversed moves are inverses. Products for
distinct edges commute when disjoint and anticommute when
incident. Thus sorting all moves by edge costs precisely
the same signs for the toggles as for K. Each sorted
block cancels because the directed counts balance. The
original products therefore agree. No electric samples
are involved. On a tree, restoring all occupations forces
balance across every cut. On a graph with circuits the
balance condition must be checked. A closed winding
that leaves a circulation is outside this conclusion.

In particular, each complete one-charge word in the
[earlier interference test](../lift/README.md) returns
all memories with sign plus. The active line and its
two direction predictions survive this change. A single
open route, or a measurement on a memory part way
through a comparison, need not have this property.

## Interchange on the unmarked line

Denote the root H, its tip A and its two other registered
neighbours B and C as in the [address table](README.md).
The first charge occupies H or A. The fresh source opens
a like charge at B and its opposite at D by a signed
write on BD. Its two-state input is supplied reversibly
to B, with the opposite partner in a fixed label. The
inverse returns whatever label reaches B to the input
register. Mathematically the opening identifies a blank
with an arbitrary input and the occupied pair with the
transferred input. Exchange these two subspaces and
act as identity on unused sectors. This is a separate
source operation. The controller does not check whether
the label came back unchanged.

Suspend ordinary evolution and control the initial
position coherently. If H is occupied, transfer it to A.
Otherwise wait the same interval. Starting at AB, take
the six spokes A,C,B,A,C,B on one branch and A,C,B,B,C,A
on the other. Each letter exchanges the hub and that
leaf. Undo the conditional first step, undo the second
source and erase the position control by the restored
occupancy. The active line is then reinstated. In both
cases every signed field write cancels and the charge
positions return. The first branch swaps the two label
inputs. The retraced branch leaves them in place.

On a star the carried link rotations can be removed
by using the corresponding local bases at the three
leaves. The hub memory product on the first branch is
the square of three different Pauli operations, hence
minus identity. Each leaf operation cancels. On the other
branch even the hub action cancels by immediate reversal.
The extra conditional transfers conjugate a scalar and
therefore leave it unchanged. The relative map at
either start in these calibrated frames is −S for the
label transposition S. The [Lean check](Interchange.lean)
gives the hub sign on an arbitrary memory vector. This
includes memory entangled with the initial position.
The [matrix test](test_interchange.py) checks all six
hub orders and all input label columns. Parallel axes
give +S instead.

For unit inputs u and v the difference port for −S has
probability (1+|⟨u,v⟩|²)/2. A permanent copy of the
branch gives 1/2. If the primary alone undergoes the
second rotation word eleven times, write its resulting
unitary as tI−i w·σ. Prepare u and v initially equal and
average over the positive eigeninputs of the three
analyzer axes. The three squared overlaps sum to
3t²+‖w‖² = 1+2t². Thus the mean difference probability
is (2+t²)/3. Parallel port actions complement the
result. Either pulse bank can infer t using only its
[single-charge comparisons](../lift/pilot.py). The
independent ordered calculation uses complex matrices,
all the writes and an explicit returning label.

## Leave all three contacts active

In a fresh preparation park the opposite partners at D
and the far root. Hold H and B occupied at the minimum
electric price, with spins defined in the same carried
frame. The labels can be prepared before the second
load, while B and D are vacant. The [work calculation](WORK.md)
includes that loading route. Start a free release with
all three spokes active at once.

Each placement has two legal transfers, making a single
six-cycle in order HB, AB, AH, AC, HC, BC. Translate the
field origin across each transfer. Along a spanning path
use the transported frames for both labels and the
memories. The omitted closing edge gets the product of
the six transfers, which is −S. The full circuit has
zero electric displacement. It uses the spokes A,B,C
twice in order and interchanges the inputs. Thus the
symmetric two-label subspace has a negative closing
link and the antisymmetric one has a positive link.
These are the triplet and singlet of the calibrated
two-state labels. Reversing the memory rule exchanges
the assignments. No exchange sign is inferred from
label antisymmetry alone.

A measurement insensitive to labels adds the two
sector probabilities with their input weights. The
negative weight equals the previously measured
difference frequency. When the electric terms are
removed, the negative six-cycle has momenta
(2k+1)π/6. Opposite momenta cancel at distance three.
The positive cycle has momenta kπ/3. At count two its
opposite amplitude has magnitude 2/3 by summing
exp(2igt cos p) exp(3ip)/6 over those six momenta.
The field-on calculation keeps the unequal prices
and quantum motion of the field. Its [matrix check](comparison.py)
propagates all four label columns together using the
actual product around the cycle.

The sign applies on this transport construction and
on the balanced histories proved above. It distinguishes
the port rules even when one-charge readings agree.
It allows other implementations with the same memory
products. Establishing physical spatial spin from the
bearings, or the statistics of charges outside the
enrolled histories, requires further evidence.
