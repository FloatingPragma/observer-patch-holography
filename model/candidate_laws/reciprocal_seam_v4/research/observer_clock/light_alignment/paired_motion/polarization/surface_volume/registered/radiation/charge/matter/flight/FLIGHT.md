# Which signal can travel between two surface patterns?

**One signed transfer produces a directional return on
each of three finite boxes.** The proof includes all
material configurations and all depth pitches visible
at the plane. The moving response can contain several
frequencies. At the first lateral pitch every one in the
isolated group costs more than the resting energy and
either field wave would imply under the squared-energy test.

[Current and field](../PLANE.md) · [Rest proof](../BOX.md) ·
[Moving bounds](moving.py) · [Scalar checks](Flight.lean)

## Experiment

Keep the two [surface readers](README.md) at plane zero.
Both use the same spin slot on the positive rail. Transfer
one lower from the store into an equal superposition of
the uniform lateral mode and pitch p = (2π/L, 0). After
one interval ask for the reverse transfer in the pattern
translated by one site to the right. Require recovery of
the neutral preparation. Repeat to the left on fresh copies.
Change p to −p. Count every attempt in the probabilities.

The two components can be controlled by an equal superposition
of two labels. Preserve the label during the work comparison
and project it back on the equal superposition at recovery.
Keep the [resting window](../BOX.md#a-finite-clock-test) on
the uniform arm. The moving arm uses work from .5 to 1.50,
1.10 or .83 at L = 3, 4 or 5 respectively. These windows
are chosen from the calculated separations. They require
coherent control, including a test of the neutral reference.
The signed current conserves occupation. The powered transfer,
controlled delays and recovery apparatus are supplied.

| L | Work of moving group | Probability in group on pitched arm | Right minus left after one interval |
| ---: | ---: | ---: | ---: |
| 3 | 1.0802–1.1903 | > .2769 | > .0689 |
| 4 | .8051–.9291 | > .1630 | > .0276 |
| 5 | .5949–.7635 | > .0585 | > .0050 |

At zero delay the absolute difference is below .00025.
Reversing pitch reverses the sign. The prediction includes
the dilution with depth and the finite clock error. These
are probabilities for translated **patterns**. A localized
charge detector requires a separate [electric reading](RINGS.md).

## Separate one moving group

Use the notation of the [rest proof](../BOX.md), with
zero free energy subtracted in all sectors. In the proof
p includes depth pitch zero. Denote εₚ by e and use d for
the checked lower bound on every nonzero ε. Work at fixed
total momentum p with one extra occupation. Below 2d the
free modes have exactly one excitation outside the four
zero slots. Their common energy is e. There are two ways
to store the extra charge.

* An occupied positive mode at p leaves two occupied
  zero slots. This space has dimension 2 × 6.
* A missing negative mode at −p leaves all four zero
  slots occupied. This space has dimension two.

All momenta here refer to responses to translations of
the booking pattern. The source on the plane can also
reach (p₁,p₂,z) for z ≠ 0. Those sectors cost at least
the smaller of 2d and ε at that momentum before subtracting
the interacting neutral energy. Positivity of the field
gives both comparisons for the full generator.

Put k = κ/N and g = kG(p). Define

    h = k Σⱼ G(p−j) bⱼ · bₚ
    t = e+a+h

where a is the neutral trial energy and b₀ = 0. First
compress to the fourteen states. Relative to t, the added
block is between −g and 4m+3g. The vacancy block is
2m+g. All four occupied zero slots have zero total β
and cost 2m above the minimum. The mixing between the
blocks has norm j = 2g√(1+bₚ₄²).

To see this, add one orbital to the filled nonzero bands
and the chosen zero slots. Its energy change in the field
is the matrix element of k Σⱼ G(p−j)(I−2Pⱼ), where Pⱼ is
the occupied one-body projector. This follows by the
[occupation formula](../PLANE.md) with no zero transfer.
The nonzero terms compress to h times identity since the
part perpendicular to bₚ anticommutes with the free sign.
On the active pair of spinors u₁,u₂ the zero terms act by
g(I−2X), with

    X = Σᵢⱼ |uᵢ⟩⟨uⱼ| ⊗ z†(uⱼ) z(uᵢ).

Here z annihilates a zero orbital. On zero, one or two
occupied slots in their span X acts respectively as zero,
the swap or identity. The remaining zero orbitals are
spectators. This gives the stated range using the zero
energy splitting of 4m. Removing a negative orbital at
−p with all zero slots filled gives h+g by the same
contraction with the opposite sign. Each of four mixing
entries annihilates the two nonzero orbitals into two
empty zero slots. The two orders give coefficient 2g.
Apply the adjoint to a unit vacancy spinor v at −p.
Summing over the outgoing positive spinors gives squared
norm 4g² Σᵢ ‖uᵢ ∧ v‖². The positive projector at p has
expectation (1−bₚ · b₋ₚ)/2 = 1−bₚ₄² on v, by
anticommutation. This gives j² for every unit v.
An [independent occupation calculation](test_shell.py)
forms all fourteen columns using every density transfer
on side three. It checks both diagonal blocks and both
singular values of the mixing matrix.

Thus all fourteen levels cost at most t+4m+3g+j by the
variational principle. The next one costs at least 2d.
The calculation checks this separation and all the
depth images with the calibrated coefficient interval.

## A lower bound including virtual transitions

At energies below t eliminate the free complement. As
in the [rest proof](../BOX.md), an upper bound on the loss
uses the inverse of the free complement shifted by t.
Let R be the rest proof's bound per determinant and
S(q) its upper structure factor, including 2b(q)₄
in the two terms touching zero. For a single determinant
of either type an upper bound is

    r = [√R + 2k ‖G‖₂ / √(e+2d−t)]²
        + 8 k² Σ_q G(q)² S(q)/(2d−t).

Here is the bookkeeping behind the two terms.

1. For transitions retaining the original excitation, a
   final state has its free energy increased by e relative
   to the same transition on the background. Pauli
   exclusions can only delete terms from those sums.
   Since t−e < a+3m, the denominators used for R remain
   valid. A replacement within the original spin doublet
   alone stays in the fourteen-dimensional space.
2. A single-orbital transition has one more contraction
   from the added or removed orbital. At each momentum j
   it is a rank-one projector times ±2kG(j∓p) before
   compression. Square and sum using the lower denominator
   e+2d−t. The triangle inequality adds its norm inside
   the square. A single replacement at zero stays in the
   compressed space.
3. For double changes that erase the original excitation,
   use the ordered direct-square bound of the rest proof.
   The original orbital can occur on either transfer.
   The sum of overlaps for that orbital is at most one.
   The other transfer contributes at most S(q) since it
   cannot use that orbital again. Discard final states in
   the compression. Every remaining denominator is at
   least 2d−t. These final occupation patterns are
   orthogonal to the retaining patterns for the given
   determinant. This gives the last term of r.

A normalized vector on the added block is a combination of
at most four orthogonal determinants. Split by the active
spinor, then use the two-determinant decomposition of a
two-form on four slots. Every vector on the vacancy block
is a single determinant. If the two block norms are x,y
the eliminated quadratic form thus costs at most r(2x+y)².
Combining with the compressed bounds gives the lower energy

    t − g − 4r − (j+2r)²/(2m+2g+3r).

The [square completion](Flight.lean) checks this last step.
For levels above t the bound holds immediately. Call this
lower energy b. Subtract the neutral interval [a−2R,a] to
get the work bounds and the lower work of every other
accessible depth or higher state.

## Weight and clock

Add a normalized positive-band spinor at p to the
neutral trial minimum. Its mean energy is at most t+g.
By the spectral theorem its squared weight on the
group is at least (2d−t−g)/(2d−b). The specified input
rail has positive-band weight (1+bₚ₄)/2. Its negative
part is blocked on the trial determinant.

The exact neutral vector has squared weight at most
η = 2R/(2d−a) + (R/(2m))² outside that determinant by
the rest proof. Multiply the two preceding lower weights
by 1−η, take the square root and subtract √η for the
possible cancelling amplitude. This is positive on all
three boxes. Square and divide by L for the plane.
Particle-hole conjugation with τ₂ ⊗ σ₂ takes h(p) to
−h(−p)ᵀ under conjugation by that matrix, reverses
excess charge and preserves its squared cost. The
corresponding withdrawal uses the other rail and the
conjugate spin slot.

Write w₀ for the resting weight and wⱼ for the weights
in the moving group. The ideal return amplitude for
offset l after one count is

    [w₀ exp(−iE₀) + exp(ipl) Σⱼ wⱼ exp(−iEⱼ)]/2

where E denotes work relative to the neutral preparation.
The probability difference is w₀ sin(p) Σⱼ wⱼ sin(Eⱼ−E₀).
All differences lie strictly between zero and π/2.
At zero delay the sine of the energy difference vanishes.

Use sixteen times the [rest clock duration](../BOX.md#a-finite-clock-test)
with the same subdivision and .003 margin. Compute the
window flag coherently, undo the Fourier analysis and
the delays, and include recovery of the original delay
register in the success criterion. The retained amplitude
at each energy is its window probability. Each differs from
the ideal multiplier by at most 1/(2 × 8006), using
floor(.003 × 2²⁴ × 7/44) = 8007 bins. The change in the
difference of probabilities is at most four times this
error. The [calculation](moving.py) propagates the actual
integer guard.

## Compare with waves at the same spacing

For each resolved group subtract the square of the resting
work from the squared moving work. Compare to the squared
angles of [both field polarizations](../../FIELD.md), the
leading long-wave formula evaluated at that pitch and the
free material frequency e. These are finite-grid tests.
Each table entry bounds the **difference remaining**
after subtracting that comparator's square.

| L | First polarization | Mixed acoustic | Long-wave formula | Free current |
| ---: | ---: | ---: | ---: | ---: |
| 3 | > .4590 | > .3058 | > .1917 | unresolved |
| 4 | > .1855 | > .1327 | > .0990 | unresolved |
| 5 | > .0372 | > .0149 | > .0015 | unresolved |

The exact relations to these field angles fail throughout
the moving group on these grids. None of the three pitches
is infinitesimal. The [weak-drive measurement](DRIVE.md)
addresses a separate small-phase comparison.
