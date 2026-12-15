# How does pair creation move one charge?

## Declared operations

Use two rings of N receivers. At each address there is an A and
a B contact, each with a home and a tip. A accepts a lower with
charge −3 in thirds and B its conjugate with charge +3. Each seat
has occupation zero or one in this spatial projection. The two
branches have opposite initial outward fields f and −f. Put

    g = π/4,   d = ((f+3)²−f²)/108,
    M = g(I−X) + diag(0,d),   κ = g/√10.

X exchanges home and tip. The [v4 exchange](../../SPEC.md)
fixes g. The [signed source](../electric_source/WORK.md) supplies
κ on one selected channel. The [site operator](physical.py)
exchanges a single across the contact. A double pays d and the
odd neutral flag of price 2g from the [two-seat encoding](../native_pairs/CABLE.md).
Consequently the contact price on either occupied word space is
the sum of one-body M terms.

Let a and b annihilate the two stocks, ordered by side, receiver
and seat. They obey the fermionic interchange rule. This uses a
controlled occupied crossing. Each pair term creates both stocks
or removes both. The amplitude for creating at Aᵢ and Bᵢ is κ.
The amplitude at Aᵢ₊ₕ and Bᵢ is −κ for sense h = ±1. The adjoints
annihilate with the same signs. Each term acts on corresponding
seats, home with home and tip with tip. Both terms act throughout
one exposure. This simultaneous sum and the relative sign are
choices. [Connector and supply records](SUPPLY.md) accompany each
changed word. The first creation by C and the free terms have
different jobs. C leaves a partner parked. Free creation changes
both moving populations together.

The [direct replay](physical.py) builds the two changes at each
allowed pair of bits, multiplying by −1 for each occupied seat
between them in the declared order. It retains all words with
N(A)−N(B) equal to zero, one or two. On the four-receiver ring
the respective dimensions are 12870, 11440 and 8008.

## Reduction and rest reading

Order the annihilators as z = (a,b†). Then z†Hz is the occupation
generator plus a constant. The B diagonal is −Mᵀ since commuting
b through b† adds its trace. The off-diagonal entries produce
the pair term and its adjoint. Removing the constant leaves zero
expectation in the empty word. In this representation all B
complementary columns are occupied on the empty input. Their
probabilities must be subtracted from one to read physical B.

At phase increment p between neighbouring ports the
[reduced generator](guide.py) is

    H(p) = [ M     D I ]       D = κ(1−exp(−ihp)),
           [ D* I  −M  ]

where M is real and symmetric. Squaring removes both off-diagonal
blocks. Each eigenvalue λ of M gives two frequencies ±E with

    E² = λ² + 4κ² sin²(p/2).

The smaller λ is m = g+d/2−√(g²+d²/4), positive at both settings.
The other is larger. The uniform port has D = 0. On the continuous
pitch extension E′(0) = 0 and E″(0) = κ²/m. Two discrete moving
ports test this law through its finite differences. They do not
measure a derivative on the four-site ring. The speed coefficient
κ belongs to this coupling. Treating it as the laboratory speed
of light would require a calibrated signal comparison.

Adding the same price to both types during release shifts m by
that price while the positive branch stays ordered. Adding η
to A and −η to B shifts every energy in a fixed imbalance sector
by the same constant. It cancels in all reported comparisons,
including neutral creation with the parked stock. The observable
rest parameter is the symmetric one. The model fixes the equal
assignment by charge reversal at mirrored fields.

## Spatial and exchange controls

The [frame test](crossing.py) retains the signed lifts of all sixty
port maps. For each of three orthogonal half turns let σ be i times
its left action on the lower. The filtered chart and a transverse
turn of its positive projection span a doublet. All 120 lifted
rotations preserve that span to within 10⁻⁹. The three compressed
σ square to identity and anticommute in pairs. A full turn gives
the negative identity. Each experiment selects h by projecting
onto one sign of σ, with the conjugate representation on B.
The frame is supplied. These are separate oriented one-dimensional
experiments.

After six counts from receiver 1 the A home at 0 has a nonzero
excess in each selected projection. The normalized excess tests
the turn and the [controlled fork](../chart_links/source.py) on
reprepared copies. Coherent support for all slots, the projection
and the fork are required. No orbit of a classical particle is
used to label the spin.

Launch aligned stocks from 1 and 3. Read the joint A home
occupation at 0 and 2. Subtract each one-input probability and
add the empty one. For a filled set of orthogonal columns the
joint occupation is the determinant of their two-port correlation
matrix. Expanding it cancels the empty terms and each individual
addition. What remains is the squared determinant of the two
added columns at the two output ports. Both paths have equal
amplitudes by reflection, since the A-to-A block is even in p.
The difference vanishes. The raw coincidence at f = 0 is .201133.
The subtraction gives −.003982 to .003702. Distinguishable paths
give .032776. Removing the interchange signs throughout the direct
word dynamics gives .072374. The count was selected for contrast.
This tests a supplied exchange rule, including how it affects
multiple simultaneous pairs.
