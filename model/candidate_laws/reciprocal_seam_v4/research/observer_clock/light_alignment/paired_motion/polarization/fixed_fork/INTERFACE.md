# How do the two readers construct the instrument?

[Detectors](README.md) · [Registration](../../survey.py) ·
[Transport](../transport.py) · [Occupied check](PACKET.md)

## 2b · From reports to ports

Use the [paired screen](../../../../../../openwave/row_26/paired_screen.md)
and [signed lattice](../../../../../../openwave/row_26/screen_area.py).
The replay checks the signed extract and the induced contact
patch with SHA-256 digests
`651ddcd147f57e932978505d7e04bb4263a8e124f43615843d2daaa120d00b6c`
and `def93614e715b4bc52d650cb08574656d5fd5328b3d96f9f54c91641f637cf2e`.
It matches endpoints by their two orders, uses the distance
between reports 0 and 1631 as one length, and aligns the
two transverse orientations. The program requires the
optical positions to agree with the signed reconstruction
within the grid tolerance. A paired report names a possible
placement in this joint survey. An elapsed time or a third
coordinate for an isolated mark would need separate evidence.

For each endpoint list all its two-link destinations.
Two reports connect when one or both endpoints make such
a step and the other, if fixed, keeps its address. Send
neutral upper 4 across an eligible two-contact path under
the [registered rule](../../../../../../dynamics.py). Two
successive services give probability p = 1/4 at the far
end. Assign relay weights πp(1−p)/4 for a move of one
endpoint and πp²/4 for both. The assignment is a design
choice. The integer offsets give sixteen directions after
including opposites. The replay checks equal weights for
the same direction, a distinct position per report and
a reciprocal inverse for every attempt.

## What do the directions predict?

For a direction d use the two-tag matrix P_d = (I+σ·d)/2
with the Pauli matrices. Each is positive since ‖d‖ ≤ 1.
For each copy a missing neighbour changes copy at the
same report. Reverse directions on the second copy.
The resulting permutations satisfy S_d† = S_−d.
Opposite directions have equal weight and complementary
tag matrices. Define

    Q = Σ w_d P_d (I−S_d),    W = Σ w_d.

Each permutation commutes with the tag matrices. The
column of √(w_d P_d) has squared norm W/2. Sandwiching
the direct sum of permutations with that column and its
adjoint gives norm at most W/2. Subtracting from (W/2)I
gives ‖Q‖ ≤ W. The Hermitian part of Q equals
Σ w_d (I−S_d)/2 by opposite pairing. Its quadratic form
is a positive weighted sum of squared neighbour differences.
Connectivity therefore forces every null vector of Q or
Q† to be constant over both copies. Both constant tags
are killed. These are precisely the resting modes.

On the empty positive band write E = √(m²I+QQ†). The
isometry from a B input v to the two rails is

    v ↦ (Q† [2E(E+m)]⁻¹ᐟ² v, [(E+m)/(2E)]¹ᐟ² v).

Its squared norm equals ‖v‖² by E² = m²I+QQ†. Applying
the [free generator](PACKET.md) amounts to first applying
E to v. This is the polar part of projecting the B seats
onto the positive band. The detector assumes that band
selector and its inverse. Estimates of m from charge
counts enter the prediction only.

## 1 · How does the small occupied check change basis?

On a separate [paid line](../paid_path/path.py) of K lowers
among N seats, a cut after i seats sees s lowers to the
right, between l = max(K−i,0) and h = min(K,N−i).
Use f = 3s − floor(3(l+h)/2) and credit
ceil(3(h−l)/2)²−f². The credit is nonnegative by both
endpoints. Fix the remaining outward field of each seat
to the difference of the next and previous offsets.
The divergence equals minus three times occupation.
Moving right changes only that cut, raises f by three
and pays from its reserve. No record distinguishes two
histories ending at the same word.

For paid transposition S, one visit up to common phase is
V = exp(−iπ(I−S)/4). It fixes identical occupations.
On a single charge V is ((1−i)I+(1+i)X)/2. Direct
multiplication gives V² = S and V⁴ = I. Sandwich the
voltage exp(iθ(n_right−n_left)) between V³ first and
V last. It gives the real rotation of angle θ on 10,01
and fixes 00 and 11. This is the exterior action since
the rotation has determinant one and the seats are
adjacent. Additive phase commands give the product of
the phases on occupied inputs.

The [compiler](../paid_path/compiler.py) eliminates each
column from the bottom with adjacent rotations after
taking out row phases. A triangular unitary is diagonal.
Reverse the eliminations after applying the diagonal
phases. Composition proves the stated occupied action.
These commands represent external preparation and
analysis with separately booked phases. The static
comparison uses neither their depth nor their work as
a measure of duration or a source of charge energy.
