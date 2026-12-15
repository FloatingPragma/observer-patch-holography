# Can the same order rule supply the signs of the occupied guide?

**Yes at the level of the joint generator.** A binary tree of
[three-port comparisons](JUNCTION.md) gives every occupation
sign, including the double occupancy that contributes to the
price. Use the resulting whole moves as simultaneous contact
terms. This is a declared Hamiltonian. The finite pulses for
performing a move separately have their own duration and bill.
The argument does not implement their simultaneous sum with
scheduled pulses.

## From spoke records to the amplitude of a path

Order the stock seats as leaves of a binary tree. Every internal
vertex has parent A, left child B and right child C. Use the
parity of the stock count below each cut. A reciprocal integer
field determines this parity after removing the fixed exterior
and the known reference filling and dividing the increment by
the charge in thirds. A parity register computed from its two
children also suffices. The construction supplies access to
these cuts. The tree is an ordering circuit, distinct from
the electrical tree that pays for a guide hop.

In the [route calculation](tree.py), the local action comes
from the exponents of the actual neighbouring transfers,
evaluated on all twelve initial ports. The output port is
unchanged and the phase is independent of it. Crossing the
parent gives identity. Crossing a child contributes the
central turn only for the left child when the right count
is odd. The reverse gives the same action. Switching the
charge from −3 to +3 preserves this central factor. Any
additional bearing used to compute a command is restored.

For a root insertion, each stock to the right of the selected
leaf is counted once, at the first splitter where the paths
part. No stock to the left is counted. Thus insertion has
factor (−1) raised to the count on the right. Removal is the
inverse. Both use the same spectator word with the selected
seat empty. For the source this agrees with the count on the
left because there are two spectators. The conclusion about
insertion uses this filling.

## A spare vacancy suffices

For i before j let m count stocks strictly between them and r
stocks after j. Start with a spare vacancy outside the root.
If i is full, take it out to the spare. If j is full, carry
it to i through the root. If the spare is full, send it to j.
The spare is empty at both boundaries. This prescription
works without a two-stock gate. Write u for the imposed
single-stock link phase from i to j. Apply its conjugate on
the return direction.

| Input at i,j | Number counted along the legs | Factor |
| --- | ---: | --- |
| 00 | 0 | 1 |
| 10 | m + 2r | (−1)ᵐ u |
| 01 | m + 2r | (−1)ᵐ conjugate(u) |
| 11 | 2m + 4r + 1 | −1 |

On the double input the two ordinary link phases cancel.
[Lean](Reading.lean) checks parity accumulation and all four
counts. The [finite checks](test_occupied.py) test every
short word through eight leaves, each possible spectator for
each of 72 seats and the partition into right siblings. The
argument uses no bound on the number of spectators. It applies
also when physical hops form a loop, because each ordered
move has the same entries on both constructions. It does not
replace the physical link phases around those loops.

## Which prices follow?

Denote the table's operation by S(u). At each contact use

    s g (I − S(s u))

where s is +1 on A and −1 on B, with gain divided by five
on the twelve-port version. The diagonal is 0, sg, sg, 2sg
before that division. On a hop the two s factors cancel.
For a bridge with single-stock hopping coefficient h use

    h (S(1) − S(−1))/2.

These expressions use the single-stock settings of the
[occupied guide](../port_motion/BANK.md), including the
bridge orientation. The charge, weak overlap phase, opposite
B price and higher-level choice of simultaneous terms are
supplied. The contact is relative to the empty-contact scalar.
The electrical prices and writes on every completed move
are unchanged. The spare and cut computations leave no
record in the declared joint transition.

The entries prove equality on every fixed filling of the
72-seat guide, including stationary spectators, time evolution
of a moving background and arbitrary untouched references.
The same route gives the outer-seat recombination and the
source creation operators on their two-stock domains. The
[generator](occupied.py) matches all 625 columns of the
paired source on the three tested drops to Frobenius error
below 10⁻¹¹. The [replay](experiment.py) uses these routed
operators for both emissions and the terminal guide.
The test disables the signed source, rotation and guide
constructors as well as the ideal selector during that replay.

## Which observations distinguish a wrong order?

Repeat one axis throughout the source. It leaves the entire
single-stock guide unchanged. The following are probabilities
from the two generators. The last column is conditional on
emission and counts a receiver finding zero or two near
stocks after the outer seats recombine.

| Battery drop | Emission | Repeated-axis emission | Repeated-axis invalid output |
| ---: | ---: | ---: | ---: |
| 0 | .857377 | .268507 | .135855 |
| 18 | .946525 | .241416 | .115344 |
| 162 | .649079 | .200172 | .260845 |

With distinct axes the [source factorization](../pair_guide/SOURCE.md)
puts one stock at each near bank on the emitted branch. The
computed weight outside that sector is below 10⁻²⁰. These
are calculations of a changed law. The [junction control](TEST.md)
instead changes the axes after selecting two valid inputs.
