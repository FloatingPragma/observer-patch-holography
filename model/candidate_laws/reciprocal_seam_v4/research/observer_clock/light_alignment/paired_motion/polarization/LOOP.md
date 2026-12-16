# What fixes the electric price?

[Observers](README.md) · [Wiring](supply.py) · [Winding test](loop.py) ·
[Store and battery](meter.py) · [Scalar identities](Polarization.lean)

## Which charges can the store deliver?

Each paired booking has two copies, two tag slots and two
rails A and B. Use 94224 binary seats and half fill them
with lower 5. Storage and unused outputs are separate.
For each fixed total inventory encode every occupation word
by a specified sequence of [reciprocal swaps](../../../../../../reciprocal_seam/electric.py).
Each delivery moves a lower through vacancies. The two
endpoints agree that the forward flux increases by three.
On the final link with empty price f²/108 the increment is

    b(f)/108 = ((f+3)²−f²)/108.

Thus the observer enclosing the receiving seats measures
−3 in thirds for addition and +3 for withdrawal. Count
orientation outwards at the receiving end. The store
has the opposite change. Use coherent decoding to the
same donors and encoding of the requested word to move
between words. This fixes every link, including on cycles.
Leaving a separate route copy would change the experiment.

Pad the output list with stores and idle wires to a power
of two N. Use the first K occupied donors and take their
sorted destinations in order. Complete the mapping by
the unused lanes. With N = 2 only one switch is needed.
For larger N join input pairs and output pairs by the
requested connections. This bipartite graph has degree
two at every vertex, including parallel edges. Colour
each cycle alternately. Each colour gives a permutation
of half the size. Split each pair by colour, route
recursively and recombine into the requested lanes.
There are 2 log₂ N − 1 stages. A splitter has one input
and two exits. A combiner has two inputs and one exit.

The [equal-price wire](../../../../turn_pairs/OCCUPATION.md)
uses two links. Put two in series with forward empty
readings a, −3−a, −3−b, b. The net price change is zero.
Set the last incoming value at a splitter to −2 and
its first outgoing values to −1. Reverse this arrangement
at a combiner. A donor starts its wire at −3 when occupied
and zero otherwise. The neighbouring exchange forks
have zero field at rest. The two lines into a terminal
pair end at −1 and −2. An ordinary store ends at zero.

At any vertex with missing outward sum h, add one
frozen path of stocks with total charge −h. Take enough
lowers to reach or pass that total from above and add
unit colours for the difference. On the first link
write h, then add each stock's signed charge for the
next link. The last outward continuation is zero.
Every trivalent junction is balanced without a path,
so no vertex needs a fourth gateway. A delivery keeps
each balance because its material and flux increments
coincide. A partial crossing can require controller work.
For each move book the difference of the two squared
readings divided by 108. Reversing the sequence restores
each charge, field and work entry. The 8-lane test checks
all 56 three-donor outputs by individual swaps and checks
the entire field after reversal. The large calculation
uses the permutation rule and price identity, without
materializing the routing network.

## Close the return

For each pair let a,b be the last routing ends and A,B
their receiving seats. Put the following fields on empty
terminals, allowing a different integer p at every pair.

| Link | a to A | b to B | a to b | A to B |
| --- | ---: | ---: | ---: | ---: |
| Reading | −p | p−3 | p−1 | 2−p |

The sums out of a and b vanish, including the two
incoming wires. At A and B the remaining outward
readings are −2 and −1, supplied by fixed colour
paths. Only the two delivery links change on occupation.
A unit change of p is a circulation, preserving every
external charge. The zero of work includes the empty
circuit cost

    C(p) = p²+(p−3)²+(p−1)²+(p−2)²

in units of 1/108. The occupied increments b(−p) and
b(p−3) are opposite. During free motion the windings
are fixed. The following comparison of filled minima
does not assume that a thermal process selects them.

## Even spatially varying windings cannot lower the filled price

Keep the same [transport Q](MOTION.md) for all windings.
Use the occupied exchange rule of the [turn test](TURNS.md).
In phase units the one-particle matrix and the array
energy on a sharp winding sector are

    h = [ −D    Q† ]       Dᵢ = (6pᵢ−9)/108,
        [  Q    D  ]

    H = fixed background + Σᵢ C(pᵢ)/108 + dΓ(h).

Here dΓ sums h over all occupied orbitals with the
exclusion rule. The lowest energy at fixed inventory
fills the lowest eigenvalues, by diagonalizing h and
using occupations zero or one in those modes.

1. Moving a single p from outside {1,2} one step toward
   that set saves at least 8/108 on the empty circuit
   since C(p+1)−C(p) = 8(p−1). It changes the rest
   of H by ±6/108 times the occupation difference of
   two seats, of norm at most one. Test the same
   minimizing input after the change. Every such step
   strictly lowers the minimum.
2. On {1,2}, D² = m²I with m = 3/108. At half filling
   the sum of the lowest half of the eigenvalues is
   at least −Tr|h|/2 since Tr h = 0. Dropping the
   off-diagonal blocks of h² leaves
   diag(m²I+Q†Q, m²I+QQ†). This can only increase
   the trace of the square root. Indeed take an
   orthonormal eigenbasis of the two diagonal blocks.
   The square root of the expectation of h² on each
   vector exceeds or equals the expectation of |h| by
   scalar concavity on the eigenvalue weights. Equality
   throughout requires each vector to be an eigenvector
   of h², hence its off-diagonal blocks vanish.
3. For uniform D, each singular value s of Q gives
   eigenvalues ±√(m²+s²), so both bounds are attained.
   Equality requires DQ = QD. The [support test](loop.py)
   connects all indices even after omitting entries of
   magnitude below 10⁻⁸. Hence all signs agree. For
   an exact check, every real move has a nonzero
   same-tag entry for each tag unless its direction
   lies on the pure Z axis. For those moves at least
   one orientation has that entry. A move with X or
   Y component also links the tags. Missing steps at
   an exposed end connect the copies, since the two
   orientations of a reflected step together give a
   positive scalar sum. The two uniform choices are
   tied. Call the filled constant rail A.

The [small comparison](loop.py) sums the occupied spectrum
for 4096 sign patterns on a separate reflecting patch.
The closest mixed choice lies .00175279 above the minimum.
This proves the neutral choice. For a charged preparation
the answer depends on which stocks may move.

## Can the circuit reduce the delivery price?

Start at either uniform minimum u. Allow the observers to
choose any static winding reachable by transporting only
lowers through vacancies, restoring the routing wires.
Keep Q fixed across comparisons. Each exchange changes
the signed reading on the traversed link by ±3. On the
link a to b the reading is p−1 even after occupation.
Thus p = u+3k with integer k on each loop. A full
circuit returns the stock and realizes a step of three
on an empty terminal pair. Requiring reachability can
only reduce the set of sectors compared below.

In units of 1/108 the extra empty price of such a loop is

    C(u+3k)−C(u) = 36k²+(24u−36)k ≥ 24|k|.

The change on occupied seats is 18k times the difference
of two occupation numbers. Even in a superposition its
mean is at least −18|k|. Summing gives a strict penalty
of at least 6 Σ|k| on every input for any nonzero change.
The [integer calculation](Polarization.lean) checks both
signs. Taking minima at the same inventory preserves the
bound. It applies to delivery and withdrawal as well
as to the filled reference. The uniform price survives
this larger class of comparisons on both full charts.
It assumes no coherent coupling between winding sectors.

There is a [counterexample](test_reference.py) to extending
that conclusion to arbitrary integer changes. A unit colour
stock taking the same four steps changes p by one. Compare
static prices if the external preparation can select either
winding separately for every tag. On the three-booking
test the charge fits more cheaply on a mixed background.
All prices below subtract the uniform filled minimum.

| Three bookings, radians per count | Withdrawal | Delivery |
| --- | ---: | ---: |
| Uniform loops | .02777778 | .02777778 |
| Best mixed loops with both tags tied | .03025822 | .03025822 |
| Best mixed loops with separate tags | .02326697 | .02326697 |

Flip the first tag at booking index 2 on both copies.
The filled price rises by .00748729. The resulting
addition still beats the uniform price after paying that
increase. The test checks both costs by occupied orbital
traces against a separate singular-value calculation.
Clipping above excludes any gain from more distant
integers. These are numerical comparisons on the small
patch. The colour paths in the main experiment are frozen.
A dynamical face field, a mobile colour source or work
to prepare it would require its own accounting.

## One charge, two charges and the switch

The constant modes have no transfer contribution. On
the chosen reference the addition costs b(−1)/108 and
the vacancy costs −b(−2)/108. Both equal 1/36. A
promotion between them costs 1/18. One resonant
battery cell gives up 3/108 in a lower transfer with
initial forward reading −2. Use two for promotion.
A controlled coupling between the two paired array
and supply outcomes has off-diagonal strength π/4.
It exchanges them after two counts and returns the
preparation after four up to phase.

For mismatch Δ = cost − credit, the switched generator
after a common subtraction is diag(0,Δ)+gX. With initial
first word the mean is zero, so at transfer probability
r the switch-off work is −g⟨X⟩ = rΔ. This accounts
for every branch in the mean, including missed transfers.
With clamped (−2,1) and a −3 supply the measured switch
terms are about +.05549 and −.05549 for delivery and
withdrawal. They cancel in the resonant promotion.

The independent store clock compares the two occupation
words at fixed total inventory. Prepare equal amplitudes,
wait six counts with no coupling, then read the quadrature
port with probability (1+sin(6 cost))/2. The signed field
range of these comparisons gives 0 ≤ 6 cost < π/2.
Invert the count bounds there. Controlled loading, the
preparation of the filled reference, coherence, gate
phases and the external clock comparison are supplied.
No price for building or maintaining the apparatus follows.
