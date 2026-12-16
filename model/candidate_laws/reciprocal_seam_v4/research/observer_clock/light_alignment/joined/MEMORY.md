# How do the local memories enter the price?

[Experiment](README.md) · [Preparation](sector.py) ·
[Two-charge rule](../interchange/PROOF.md) · [Tests](test_joined.py)

## Cycle readings

At each of the 5111 active holders order the active ports
by peer address. Assign X, Y, Z in that order. On a hop
apply the two endpoint Pauli matrices together, writing
Kₑ for their product. Reverse with the same Kₑ. Use a
separate two-state label with the [half turn](../lift/PROOF.md)
−i n·σ in increasing address order and the adjoint
in reverse. Here n is the normalized signed difference
of the two [slow response points](../bearings/VOLUME.md)
at that link, positive minus negative in the signed row.
Use identity on a zero row. The registered bridges are
exactly those 261 rows. All hops make the full signed
electric write. The choices of turn, scalar phase and
memory operations are construction inputs.

For each fundamental cycle measure the ordered product
of the Kₑ divided by the product of the following phases
along the cycle, i in increasing address order and −i
in reverse. The target result is +1. Measure the memories
directly with the charge absent. The phase convention
concerns this additional preparation. The balanced
[contact words](../lift/README.md) alone cannot fix it.

Why can these signs be prepared together?

* In a simple cycle each visited memory sees exactly
  two different Pauli matrices, so the product on that
  memory is i times a signed Pauli matrix. Division by
  the prescribed phase gives a Hermitian involution
  even on an odd cycle.
* It commutes with every Kₑ. An edge on the cycle
  anticommutes at both endpoints. A third port at a
  visited site commutes with the product of the other
  two. Thus the cycles also commute with one another.
* A nonempty sum of basis cycles modulo two includes
  a vertex of degree two in the surviving edges. Its
  Pauli product is nontrivial. Thus no nonempty product
  of checks is scalar. Expanding any joint projector
  shows that only the identity term has trace, giving
  rank 2^(5111−1677).

The code checks the full binary rank and local commutation.
Keep every measurement outcome. Given a mismatch bit for
each check, solve the binary equations for a product of
local X and Z turns that anticommutes with exactly the
failed checks. A row Xˣ Zᶻ has sign change z·a + x·b
modulo two under Xᵃ Zᵇ. The independent rows make
every correction possible. The replay verifies the
zero pattern on the full graph and every pattern of a
two-cycle control. It does not sample the full memory bank.

## One moving input

In the chosen sector, every closed one-charge path has
the specified product of phases on the memories. Indeed
divide each closed path by that product. Each normalized
simple cycle commutes with all links and squares to one.
Removing an immediate return changes nothing. Splitting
a repeated vertex into two loops is multiplicative since
the inner result commutes through the intervening links.
Equivalently, insert paths to and from a fixed root
along a spanning tree between successive steps. Each
non-tree edge contributes a fundamental cycle or its
inverse. The normalized result therefore factors through
the cycle space modulo two. The checked basis suffices.

From a root choose any path to each address j and divide
the ordered K product by the ordered phase. Call the
result Fⱼ. Path independence gives Kₑ Fᵢ = i Fⱼ for an
increasing hop. In these position-dependent coordinates
the residual memory factors out, leaving the two by two
transport n·σ on resolved increasing hops and iI on
bridges. This proves the reduction used in the [field
calculation](FIELD.md) for all single-charge paths.
The parallel price control takes the label to −iI on
every increasing hop. That choice cancels the prepared
memory phase and recovers the flat comparison.

A common proper rotation of the pulse frame conjugates
the Pauli matrices. A reflection can be implemented by
complex conjugation followed by a proper rotation.
Conjugation changes iI to −iI on bridges. Removing a
bridge disconnects the graph, so changing the sign at
every site of one component restores that phase without
affecting any other link. Real field translations in
oscillator position coordinates are unchanged. The price
and the real interference probabilities are invariant.

When a second like charge enters, use the actual Pauli
operations. Treating every memory effect as an independent
link phase there would lose the exchange sign. Only the
[balanced two-charge histories](../interchange/PROOF.md)
used in the analyzer have the stated permutation action.
