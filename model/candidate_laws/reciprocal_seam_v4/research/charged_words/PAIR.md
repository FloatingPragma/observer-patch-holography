# Does the turn sign predict the exchange sign?

**Independent charges fail this test.** Prepare two strict
openings on one tree, placing one lower on each side.
The two uppers are held. At the near seats each receiver
reads −3 on its cut and +3 at the peer. The [booking](source.py)
exchanges corresponding seats by whole transpositions.
At the end the ordered address pair (i,j) becomes (j,i).
The tree fixes the electric record and the booked moves
have unit amplitude. On address amplitudes M the
[measured overlap](statistics.py) with idle is
the inner product of M and its transpose.

Two independent inputs u and v therefore give |u†v|².
The aligned reading is +1 and orthogonal inputs give
zero. Copying their sharp addresses before exchanging
reduces the aligned reading to 1/90 on the tested input.
An antisymmetric input gives −1. Adding a central turn
on one side also gives −1 for aligned charges. Those
last two experiments supply the sign in different ways.

## A changed two-body law

The [alternative](separation.py) has two charged inputs
at opposite ports of a twelve-port chart. The six axes
are unordered configurations. Take aligned spin inputs
and carry their frames without turning either spin.
Introduce one shared neutral address on the same twelve
ports. The pair acts on this address through its measured
axis. The code treats this as an extra register. It does
not derive it from two independent openings.

Let Pⱼ be the vertex permutations on the twelve ports,
A their sum and J the adjacency of the icosahedron.
The integer table gives A = 2I+2J. At axis x prescribe

    Hₓ/g = 12I + A + Σₖ₌₁⁴ (I−Pₓᵏ).

The last term costs zero on the fixed space of the
fivefold group and five on its complement. It is
unchanged if x is replaced by its opposite x′. This
term compares the neutral address with the charge
axis. The turn reference sign is the same as in the
[single-charge test](SPIN.md).

Write B for the antipodal permutation. On the odd
space J² = 5I. On the even space J acts as the
complete six-vertex adjacency with eigenvalues 5
and −1. Both facts follow by counting the two-step
paths. On the odd space the fivefold fixed vectors
have one amplitude on the poles and one on the
other two rings, with opposite signs at antipodes.
The least line is unique. Its unit vector is

    fₓ = (I−J/√5)(eₓ−eₓ′)/2.

It has J eigenvalue −√5, energy g(14−2√5) and
fₓ′ = −fₓ. The other fixed odd line has eigenvalue
+√5. The first excited price is 12g from the even
space. This gives a gap of 1.941611. These numbers
are predictions of the extra comparison.

## Carry the separation

A short move from axis x to axis y sends port x to
the unique neighbour among y and y′, moving both
charges. Apply a chart permutation making that move
to the neutral address as well. It carries fₓ to the
corresponding f at the destination since it commutes
with J and B. All five rotations with the same directed
endpoints agree on the line. No phase is attached to
a charge exchange.

It follows for every closed sequence of such short
moves that the final neutral amplitude is +1 against
idle if the directed end returns and −1 if the charges
exchange ends. This conclusion refers to the **joint**
comparison. A different sign convention for any local
line cancels around the loop. The [tests](test_separation.py)
check all twenty triangles. Ten exchange ends and ten
return them.

| Control on an exchange triangle | Return contrast |
|---|---|
| One neutral address carried by the pair | −1 |
| A separate neutral mode on each charge | +1 |
| Opposite turn price, with the same rotations | +1 |
| Project at each stop without carrying the neutral address | +1/(5√5) before conditioning |

With two independent modes the signs multiply to +1.
Reversing the price sign selects the constant line.
With projections alone each short overlap costs a
factor −1/√5 in the directed convention. An observer
can obtain the same shared sign by externally commanding
the neutral route. An exchange loop alone cannot
establish an autonomous interaction.

## Withhold the charge arrivals

Allow the pair to move along every edge between axes at
once. The [72-input generator](separation.py) has diagonal
blocks Hₓ+5gI and off-diagonal blocks −gP for the carried
permutation, using its transpose for the reverse. All
hopping permutations have entries zero or one. A
receiver resolves only the occupied axis at the stop.

On the six lowest lines the signed adjacency S has
entry +1 for neighbouring representatives and −1 for
neighbouring opposite representatives. Equivalently
it is J on the antipodally odd basis. Thus S² = 5I,
its diagonal is zero and the probability of returning
to the initial axis is cos²(√5 gt). Reversing the
turn reference gives the ordinary complete graph
and return (26+10 cos(6gt))/36.

| Neutral comparison | Calculated return at count two |
|---|---|
| Carried shared address | .868684 |
| Charge motion with frozen address | .591286 |
| Reversed turn reference | .444444 |

The [replay](__main__.py) draws 100,000 categorical
outcomes per stop, seed 563. For the two predictions
at four stops the 99% simultaneous count tolerance
is .006074. All simulated returns lie within it.
These are tests against the full generator on the
declared input. Independent two-body records would
be required to select the interaction.

There is also a work test. On the original ground line
an abrupt change to another axis raises the lock
price by 4g = π. The fivefold average projects onto
the new line within the same three-dimensional
eigenspace. The squared overlap is 1/5. Carrying
the line removes that cost. Enabling the extra
comparison from zero at fixed separation costs
7.483167 on its lowest line, before pair motion.
This price is absent from the single-charge work
experiment. The construction provides no source for
a shared mode at arbitrary separations or extension
to many charges. It cannot establish electron
statistics on the registered v4 release.
