# How can the charged address turn?

## Use one lower on every branch

Give each signed [chart word](../../CHARTS.md) a distinct
address in the [electric tree](source.py). A chart command
h carries the occupied address x to hx. Right translations
x ↦ xh commute with the left commands. Each permutation
can be booked with whole endpoint transpositions on the
near seats and the same transpositions on the far seats.
Both copies of every current change with the moves.
The outward charge of the occupied tree is −3 in thirds
throughout an internal translation.

This construction uses the chart matrices to identify
products. **No two-level rotation is applied to the
material stock.** The extra resources are distinct
addresses for both lifts, coherent path comparisons and
the ability to book the indicated permutations. Merging
the two lifts gives the identity for the central turn.
Copying the address before a turn removes interference
between distinct electric histories.

## Extract the spatial pair

Write Lⱼ for left translation by vertex turn j, Z for the
central permutation and A for the sum of all twelve Lⱼ.
Opposite turns are inverses. A is real symmetric and
commutes with every translation. Compare each turn with
negative idle, giving the price g(12I+A). This reference
sign is a choice. The opposite sign puts the constant
input at the bottom.

The [integer calculation](words.py) verifies the group
table, the two anticommuting lifts of orthogonal half
turns modulo Z and the identities

    (A²+6A−36I)(A+3I)(A−2I)(I−Z) = 0,
    (A²−4A−16I)A(A−12I)(A+3I)(I+Z) = 0,
    tr[(A+3I)(A−2I)(I−Z)] = 720.

On odd inputs the two irrational eigenvalues
λ = −3(1+√5) and μ = 3(√5−1) have equal multiplicity
since the operator is integral. Their joint contribution
per copy to the displayed trace is 180. Each has
multiplicity four. The lowest eigenvalue is λ and every
other eigenvalue is at least −3. The projection is

    P = (A−μI)(A+3I)(A−2I)(I−Z) / [2(λ−μ)(λ+3)(λ−2)].

On this space the right half turn R squares to −I.
Its two conjugate eigenvalues ±i therefore select two
complex doublets. Starting at the identity address and
selecting either right sign and the lowest price gives
probability 1/60 by translation symmetry and trace.
For the second input translate the starting address by
an orthogonal half turn. The two are orthogonal since
their left half-turn eigenvalues are opposite.

## Prepare the signal with finite flags

On a sharp address compare Z with idle and retain the
difference. Select either sign of R with (I ∓ iR)/2
using a calibrated relative quarter turn. Apply
(A+3I)/16, (A−2I)/16 and six copies of (A−4I)/16.
Each flag uses an equal choice of sixteen paths, the
twelve vertex bookings and four idle paths. Refuse one
idle path on the first flag. On the second give one
idle path the plus sign and three the minus sign.
Use four minus signs on the others. Recombine into the
uniform output and reject the other outputs. The path
splitters and coherent reference are supplied.

The two polynomial zeros remove the rational odd
eigenvalues. The sharp inputs have equal projected norms
in the two irrational eigenspaces for either right sign.
The ratio of unwanted to wanted amplitudes is bounded by

    |(μ+3)(μ−2)/((λ+3)(λ−2))| |(μ−4)/(λ−4)|⁶ < 1.4 × 10⁻¹¹.

The calculated acceptance is .000245408. Both components
are exactly odd under Z. The central turn sign is therefore
exact even on a finite accepted preparation. It is
insufficient by itself to establish spatial spin.

## Compare the rotation with bearings

The [independent ten-route calculation](../charged_ring/exact.py)
gives an irreducible doublet T with vertex sum λI whose
three analyser directions rotate with the spatial chart.
Irreducibility follows from its anticommuting half turns.
There is an exact check on the address implementation.
For any unit vector b in that doublet set

    F_b(v)(x) = b† T(x)† v / √60.

Then L(h) F_b(v) = F_b(T(h)v). The sum of the 120
conjugates of bb† commutes with T, so it equals 60I
by its trace. Thus F_b preserves inner products. Two
orthogonal choices of b have orthogonal images by the
same argument with the cross term. Taking the two
half-turn eigenvectors of T gives the two right signs.
Their images exhaust P by dimension. This transfers the
spatial comparison without using T to prepare the stock.

The [independent check](test_words.py) aligns the
receivers' axes using two vertex turns. It compares all
120 rotations and the central sign on both copies.
The largest matrix error is below 10⁻¹². The same test
compares the two projections to those from F_b.

There is a size cost to insisting on pure permutations.
In a faithful two-dimensional special unitary action a
nonidentity element cannot fix a nonzero vector. A
coordinate functional on the doublet fixed by the
stabilizer of an address must therefore vanish unless
that stabilizer is trivial. Some coordinate is nonzero.
Its orbit has 120 members. This lower bound concerns
permutations of sharp addresses carrying this faithful
doublet. It does not apply to a general interferometer.

## Does the spin accompany the moving price?

[Replace](motion.py) the internal turn operator of the
[two-contact comparison](../paired_contacts/LAW.md)
by g(12I+A). Use the two native position exchanges on
the lower and upper. Translate the lower between patches
by the same full bookings on each charged address.
Within the odd sector use i times the left half turns
for the three signed axes. On the even sector use the
forward direction. This extension is the Hermitian
involution i(L−L†)/2+(I+Z)/2. All commute with A.
The extra six path terms and route price are parts of
the changed release. Equal-depth repetitions of the
tree shift the common approach price only.

At alternating pitch the six comparison terms sum to
6gI. On both selected copies the full generator
reduces to the native two-contact generator plus
g(18+λ)I. This holds for every placement amplitude
and any untouched reference on these inputs. At each
of 64 pitches the [tests](test_price.py) intertwine the
480-input matrix with both light and heavy spin pairs,
on each copy. The dispersion on the selected subspace
is exactly the [two-contact dispersion](../paired_contacts/LAW.md).
The first unused route costs g(−3−λ) extra. Even allowing
the full adverse orbital shift √((w+g)²+36g²), its
least price relative to the centre exceeds .30 on
this preparation. The bound follows from anticommutation
of the placement part with the path term of norm at most
6g. A filled preparation would have to include both
copies of each negative pair.

The held-out comparison uses phase π/4 along the second
axis and spin filters of either sign. From the native
clock and electric bills the light input predicts local
sum probabilities .809883 and .188893 at two counts.
Propagation of the charged addresses gives these values
on both copies. Removing spin steering gives .188893
on both inputs. This test assumes the added path coupling.
Free isolated v4 contacts alone have no interpatch
dispersion.
