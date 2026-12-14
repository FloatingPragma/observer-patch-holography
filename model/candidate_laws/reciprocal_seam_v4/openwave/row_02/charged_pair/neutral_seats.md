# Can a neutral companion hide a second state of the weighed charge?

**On the eight receiving holders, the only preparation with the
entire bare charge history is uniform over the allowed neutral
positions, for each fixed number of uppers.** Within any proposed
two-dimensional code on the same held line, some two inputs differ
in a charge probability at 1950 by more than .00043. This tests
whether spin information could reside in the neutral labels without
changing the measured charge motion.

[Observer experiment](neutral_seats.py) · [Readings and digests](neutral_seats.json) ·
[Integer multiplicities and independent dynamics](test_neutral_seats.py) ·
[Replay](README.md#replay)

## 2a · Give the line every neutral position

Use the [localized lower launch](send_line.md) on the Level 4
guide, seed 2026120113, release `20261203-electric-seams-v1`,
manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`.
The [launch receipt](send_line.json) fixes the integer waits,
sharp starting side, random delay and all four fields. Retain
the strict source reports, parked donor and all electric costs.
These are simulated follow-ups. After the whole delivery, the
seven remaining receiving seats may hold vacancy or neutral upper.
Declare k uppers at fixed k from zero through seven. This changes
the supplied stock for k > 0. Both neutral labels have zero charge.
No exterior write needs to change.

The lower stays in the first two-holder cell during preparation.
At its lower price, the three other cells must be even under
exchange. An odd pair costs another 2g. The first cell's neutral
label accompanies its vacant or occupied alternative as the lower
moves between the two sites. The charge turn and the waits act
identically for either label. A basis of neutral inputs therefore
lists the numbers of uppers in four groups of sizes (1,2,2,2).
Within each group take the uniform sum over positions, normalized.
Keep arbitrary coherence between these basis directions. The
undisturbed lower line is the same in all of them. The finite
calendar gives the [same error bound](send_line.md#1--how-the-controller-selects-a-stationary-line)
on their superpositions.

At k = 3 there are 13 such basis directions. Use each alone and
each distinct pair in an equal superposition with relative phase
1 or i. The 169 inputs and their calibration are supplied. Release
the complete receiving arm. Observer 1950 asks only whether it
has the lower after n = 1 through 64 sweeps of two continuing
records each. Use fresh copies. Include misses. The sharp inputs
are in lexicographic order, then pairs in increasing index order
for each phase. The receipt gives the first input in full and
commits all 64 × 169 rates per field as row-major little-endian
signed 64-bit integers in ten-millionths. The replay regenerates
every entry from reciprocal writes and checks the digests.

## 1 · Which directions are visible?

Number the seven neutral places from left to right, skipping
the current lower. A hop preserves their order. A contact between
two neutral seats acts by a linear combination of identity and
a transposition. The sum T of all 21 neutral transpositions
therefore commutes with every turn and every charge question.
It also preserves the input space, since this space is symmetric
within each of the three pairs.

On the thirteen inputs T has the following decomposition.

| Eigenvalue | Dimension | Real dimension of Hermitian effects |
|---:|---:|---:|
| 21 | 1 | 1 |
| 14 | 3 | 9 |
| 9 | 5 | 25 |
| 6 | 4 | 16 |

To check it, list the 35 three-element subsets of seven places.
For each subset count where each transposition lands by group
counts. The row is constant within each group orbit. On this
integer matrix test the four products of T−bI over the three
other proposed eigenvalues b. Each product has range in the
specified eigenspace and trace equal to the displayed dimension
times the product of the eigenvalue differences. The dimensions
sum to thirteen. This argument uses unnormalized orbit sums.
The top direction is uniform over all 35 subsets.

Each charge effect is thus block diagonal. There are at most
51 independent real directions. Recover each diagonal entry
from a sharp input. Subtract the mean of two diagonal entries
from the two pair probabilities to obtain the real and negative
imaginary parts of the corresponding entry. Multiply these
components by √2 to preserve the Frobenius norm. Stack the
resulting vectors as 64 rows.

| Initial f | Singular value 51 | First input at sweep 50 | Same trial with neutral exchange off |
|---:|---:|---:|---:|
| −1 | .01779928 | .198256 | .680112 |
| −2 | .02004821 | .203906 | .662504 |
| 0 | .01440356 | .185496 | .648201 |
| −3 | .01845735 | .199819 | .601183 |

The code checks 51 left and right trial columns, their Gram
errors and the norm of the equation residual, each below 10⁻¹⁰.
On their right span the least gain exceeds .0141 before rate
errors. With absolute allowance 10⁻⁷ per simulated probability
including rounding, each reconstructed real coordinate changes
by less than 3 × 10⁻⁷. The whole table changes by at most
104 times that much in Frobenius norm. Thus the gain exceeds
.014 on the full block space. An [independent calculation](test_neutral_seats.py)
exponentiates both 280-dimensional generators and uses the
ideal stationary ray. Every charge effect agrees entrywise
within 10⁻¹⁰. These bounds are for simulator probabilities.

## What this excludes

Write D for dropping off-block coherences. For two inputs with
density difference Δ and largest charge-frequency difference ε,

    .014 ‖D(Δ)‖_F ≤ 8ε.

The uniform direction reproduces the bare history because all
neutral exchanges leave it fixed. Equality of every frequency
forces unit population in that direction, hence the same pure
input. At resolution ε the weight outside it is at most 8ε/.014.
Any odd neutral-pair probability is bounded by the same weight.
An exactly odd pair therefore changes at least one charge
frequency by more than .00174. This connects the
[exchange-sign alternative](fork.md) to a motion test when the
tested pair belongs to these seven places.

Now take a two-dimensional code and one unit vector in it.
Some block has weight at least 1/4. Project onto its normalized
component in that block. This rank-one question compressed
to the code has one eigenvalue at least 1/4 and one zero.
For those two eigenvectors ‖D(Δ)‖_F is at least 1/4. One stop
therefore distinguishes them by more than .00043. This argument
allows all coherent choices of the two code directions. A single
pair of indistinguishable states would be insufficient to
establish an invisible qubit.

**Why three uppers suffice.** Interchanging vacancy and upper
covers k and 7−k. Below k = 3 let R be the sum of all single
vacancy-to-upper changes. On k uppers, R†R−RR† = (7−2k)I
by cancelling changes on different seats. Thus R is injective.
Its isometric part R(R†R)⁻¹ᐟ² commutes with permutations in the
sense of intertwining the two inventories. It preserves the
within-pair symmetries, the uniform direction and each charge
comparison. Iterate to embed each smaller experiment in k = 3.
This is a proof about separate preparations. There is no physical
stock conversion during flight.

**Control.** Suppress exchanges between two neutral labels,
preserving every charged contact, route and electric write.
Now their order is fixed. Every neutral input has the same
charge history and the table loses its separation. The
50-sweep comparison was chosen after viewing the records.

The result concerns this held line, a fixed inventory and a
code carried by upper and vacancy positions on this path.
An [isolated reference](companion.md) permits a coherent comparison
between different arm inventories at fixed total stock. The
charge-only bound above imposes no spatial spin interpretation
or free electron rest energy on that comparison.
