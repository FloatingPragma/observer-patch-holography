# Why does the switch refuse at .028?

[Observer comparison](README.md) · [Calculation](threshold.py) ·
[Field convention](../mobile/FIELD.md) · [Small field check](test_joined.py)

## A finite matrix for the prepared memory signs

Use the [cycle preparation](MEMORY.md). If i is the start
of a hop to j, write R for the two by two rotation including
the memory phase in the transported frame. Write D(α)
for the real oscillator displacement. Drop the nonnegative
static remainder after subtracting the base B. In the
coordinates of the separate vacua, the resulting form is

    Σᵢ ⟨ψᵢ,Nψᵢ⟩ + g Σ_{i→j} ‖ψⱼ−D(α)Rψᵢ‖².

N is the sum of the 1677 modal prices times their occupation
numbers. Count each link once, with g = π/4. The zero point
is the same in all placements. The vacuum block A has
diagonal g times the degree and off-diagonal −g exp(−‖α‖²/2) R
in row j and column i, with the adjoint on reversal. Use the
[excited complement argument](../blank/BOUND.md) at t = .0282.
For an ordered pair of incoming writes e,f ending at one
holder, multiply its correction entry by Rₑ† R_f. Keep the
signs on the displacements as well.

Using N alone on the excited complement left the .028
comparison undecided. The following estimate recovers
part of the price of moving a single field quantum.

## Compare the endpoints at half the displacement

Work only on the excited complement. Split each component
into a one-quantum part x and a part y with at least two
quanta. Denote the one-quantum projection by P₁.
Translate the link difference by D(−α/2) and project onto
one quantum. With u = α/2 the one-to-one block for either
direction is

    M = exp(−‖u‖²/2) (I−uuᵀ).

For example, differentiate the coherent matrix element
exp(−‖u‖²/2 + s·v + s·u − u·v) in the two unnormalized
coherent arguments s,v at zero. Put r = max ‖α‖² over
the links and K = exp(r/4)/(1−r/4)². Here r < .053.
Then ‖M⁻¹‖² ≤ K. For either sign of u the map
F = M⁻¹ P₁ D(u) restricted to the higher part satisfies
FF† ≤ (K−1)I. Indeed the full product is M⁻¹ M⁻† and
the one-quantum input alone contributes I.

After applying M⁻¹ to the projected difference the
one-quantum terms give exactly xⱼ−Rxᵢ. Bound the other
two terms by √(K−1) times each higher norm. On the higher
space N−t ≥ 2/20−t. Assign each incident link at most
a third of a share s = .4 of this higher form at the
endpoint. Weighted Cauchy then gives a coefficient of at
least

    [K/g + 6(K−1)/(s(2/20−t))]⁻¹ > .098

on ‖xⱼ−Rxᵢ‖², paid by that link and those two assignments.
There are at most three incident links. Keep .098 on the
links within six steps of the largest bridge tree, 40
addresses. Discard the other excited hopping terms. Keep
the full one-quantum price and 1−s of the higher price
everywhere. All links remain active in A and in the
coupling from the vacuum.

## Invert the smaller comparison

On each mode of price θ the retained one-quantum operator
after subtracting t is (θ−t)I + .098 L. The link form of
L is the sum of ‖xⱼ−Rxᵢ‖² on those internal links, extended
by zero elsewhere. For each eigenvalue d of L subtract

    1/(θ−t) − 1/(θ−t+.098 d)

from the diagonal inverse on that component. Contract with
the actual vacuum to one-quantum columns. These include the
incoming hops from outside the 40 addresses. On occupations
two and above divide both the unreserved correction and its tail
by 1−s. This is an upper bound on the Schur correction
because the inverse reverses the order on positive forms.

For the raised-site test at t = .0369, add .025 on the
seven sites in A alone. Discard the same addition on the
excited complement and use the original N bound there
with s = 0. No recovery term is needed.

## How large are the allowances?

Subtract the correction and tI from A. In both tests
subtract a further .00008. Check a sparse square as in
the [blank calculation](../blank/BOUND.md) using the
real block representation of each complex factor. The
maximum absolute row remainder is below .000005 in each
replay and the occupation tails are below 10⁻¹¹.
The integer products verify the rounded squares. The
preceding floating field reduction, trial, mode solve
and rounding of its inputs are numerical calculations.
Their floating point errors are outside the bounds.

After common alignment, each [reconstructed point](../bearings/VOLUME.md)
has error below 2 × 10⁻⁹. Normalizing the measured
difference changes the direction by at most 8 × 10⁻⁹
divided by its length. The shortest resolved length
exceeds .0003147. Each rotation changes in norm by the
same allowance. The operator change, bounded by the
maximum block row sum of the hopping differences, is
below .000060. Subtract the computed allowance from
each lower endpoint and add it to the upper trial mean.
A bridge uses no direction. The upper calculation uses
the Rayleigh quotient on the actual vacuum column,
including the calibrated static remainder. It needs no
claim that the numerical eigenvector is exact.

The bound assumes the principal field frequencies.
It concerns the chosen reciprocal phase convention and
cycle records. A trial chosen outside that sector requires
its own comparison.
