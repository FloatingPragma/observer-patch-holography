# Can the same line turn both the charge and the port memory?

**Using the measured line twice loses the exchange sign.**
The rotations of a single charge still pass at both hubs.
The distinction is visible when the two inputs exchange.

[Design](DIRECTION_PLAN.md) · [Calculation](directions.py) ·
[Tests](test_interchange.py) · [Exchange](PROOF.md)

## Read the aligned difference port

Take three unit axes a, b and c in the local memory and
write P(a) = a·σ. For the [six transfers](PROOF.md) each
leaf returns its memory. In the carried frames identical
aligned labels return as well. Up to renaming the axes,
the hub action is Q² with Q = P(c)P(b)P(a). A preliminary
parking move conjugates this result unitarily.

The Pauli product gives Q = i d I + v·σ with d the signed
triple product c·(b×a) and v real. Unitarity gives
d² + |v|² = 1. The difference amplitude (I−Q²)/2 is
d² I − i d v·σ. Its squared modulus is
[d⁴ + d² |v|² = d²](Interchange.lean) for **every** memory
input, including one entangled with the initial charge
position. The squared determinant equals one exactly for
perpendicular axes. A probability of at least 1−ε bounds
each absolute pairwise dot product by √ε, since d² ≤ |b×a|²
and the same holds for the other pairs. This inference
assumes the specified Pauli operations and coherent paths.

## Try the measured lines

At each endpoint use the same Hermitian factor P per link
in both directions. Its sign convention cancels on the
balanced histories. Keep the original label transport.
In the [survey](../lift/paths.py), outward signed differences
around each enrolled three-port holder sum to zero. Each
dual vertex enters once with either sign. The calculation
checks the sums as integers before normalization. Thus the
three lines lie in a plane. Two ports always admit a plane.

This actually fixes the result on **every** balanced legal
vacancy walk in this domain. Choose a basis separately at
each holder. Each P in its plane has off-diagonal entries
exp(∓iφ). Arrivals and departures alternate since a holder
takes at most one charge. Balance gives equally many of each
on every port. Each angle therefore occurs equally often in
odd and even slots. The even product is diagonal with phases
given by opposite alternating sums, both zero. Every local
memory returns with sign plus. In particular the exchange
gives +S and the single-charge words keep their rotations.

Both [pulse reconstructions](../lift/pilot.py) give squared
determinants below 10⁻¹⁴ at both hubs. This is a numerical
consistency check of the plane identity. The two computations
use the same simulated response. With the eleven rotations
and three input settings of the [contact experiment](README.md),
the direct rule gives mean difference probabilities .000274
at 1207 and .200497 at 1197. The perpendicular rule gives
their complements.

## What supplies the third axis?

Use the line HA for x and normalize the cross product of x
with HB for z. Their angular sines are .908 and .954 at the
two hubs. Take y = z×x. The [local rule](fork.py) associates
the axes x, y, z with ports in increasing peer order. The
readings suffice to implement this convention. Any other
orthogonal frame at each holder gives the same balanced
signs. Those signs alone cannot locate a normal axis in
the observers' surroundings or establish a third spatial
direction.
