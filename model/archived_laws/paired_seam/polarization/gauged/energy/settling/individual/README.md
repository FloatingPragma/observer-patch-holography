# Can an observer separate the cost of adding and removing one occupation?

With a cyclic charge reference, yes. With integer charge
conserved throughout the comparison, the same observer can
measure their **sum at one home**. These are preparation
costs in radians per tick of A. The distinction matters
even at fixed wiring, occupation and interaction.

On Level 1, for the stronger interaction and the first spin
of the charged weak component at A, the two readings give

| Material work | Lower | Upper |
| --- | ---: | ---: |
| Remove | 0.462303 | 0.462307 |
| Add | 0.478405 | 0.478409 |
| Sum from five charge-preserving transfers | 0.940711 | 0.940713 |

Run the [settling report](../README.md) and read the individual
entry. These are calculated intervals for the stated resolution.
The terms exclude the price of the prepared path and its
local interaction with matter. No trial prepares a lone
unbalanced charge at zero flux. The charged weak label is
a mode of Paired Seam. Neither its identity as an electron
nor the interpretation of either work reading as rest energy
has been established.

## 1 · Three pairs with exact integer conservation

Start from the settled word. Use alternate vertices A, B and
D of the same hexagon as the [two-path experiment](../ROUTES.md).
The [triangle calculation](triangle.py) reports their addresses.
On Level 1 these are 16, 17 and 15. Use A's supply of matched
exposures for all comparisons, including the side between
B and D. The preparation, common control and clock rate
of 0.0125 transport units per tick of A are supplied.

For a directed path $x\to H\to y$ prepare a coherent comparison
of the ordinary word with a transfer from the ordinary mode
at $x$ to the opposite mode at $y$. Include its electric line.
Use the same spin and component on both ends. This two-arm
rotation preserves total number, parity and integer charge.
The two arms satisfy local Gauss balance separately. Write
$P$ for their signed phase difference per tick. The two
endpoints are not neighbours, so the matter work adds.

To subtract the field contribution, at each end choose the
face avoiding H. Check that the face misses the opposite
star. Compare the cost of a circulation of the transferred
charge on this face before and after the transfer. Denote
the two costs by $O_i,L_i$ and its length by $n_i$. On
the uniform word $O_i/n_i$ gives the field cost per link.
The two readings must agree within uncertainty.

The price $f$ of the transferred charge contributes $f/2$
at each end of a link. With the neighbour weight $1/3$
the share at the endpoint of the path is $5f/6$. On the
added face it is $5f/3$. The changed matter trace at the
endpoint sees twice the path share in $L_i-O_i$. No link
belongs to both the short path and the face. The material
part of the transfer is therefore

$$
 M_{xy}=P-\sum_{i=x,y}\left(O_i/n_i+(L_i-O_i)/2\right).
$$

The [reader](triangle.py) takes only these phase intervals
and the booked paths. It uses no value of $f$, mixing or
interaction strength. Write $M_{xy}=r_x+a_y$ for the
removal and addition costs. For example,

$$
 r_A+a_A=M_{AB}-M_{DB}+M_{DA},\qquad
 M_{AD}=M_{AB}+M_{BD}+M_{DA}-M_{BA}-M_{DB}.
$$

Withhold the last orientation $A\to D$ and test it after
the other five. The five measured sums join the three
removals and three additions in a connected graph. Thus any
two decompositions differ by adding one constant to every
removal and subtracting it from every addition. This freedom
leaves all three local sums unchanged. It rules out inferring
the separate values by simply halving the sum.

## 2 · What a cyclic charge reference changes

This is a different instrument. Use the twenty occupation
change bits $x$ at A. The first ten remove ordinary modes
and the last ten fill opposite modes. Keep the neighbours
settled. Let $Q(x)$ be the resulting integer charge change.
The slot labels in the electric branch are
$(-1,-1,-1,3,0)$ repeated over spins, with reversed sign
for removal. The link register sees $Q$ modulo 13.

In each comparison rotate coherently between two orthogonal
occupation words with the same fermion parity and the same
residue. The rotation is the two-dimensional unitary in
that block and identity on the complement. It commutes with
parity and the cyclic gauge action. The apparatus supplies the
work and any even change of number. For nonzero residue
$q=\pm3$, use outward flow $-q$ along the short path, with
B carrying $-q$. B can use the opposite weak change and a
neutral change to keep its parity even. Leave B identical on
the two arms. Zero residue needs no path. In the global
control keep the same occupation settings but all flux zero.

The material work has the exact form

$$
 W(x)=\sum_i w_i x_i+\sum_{i<j} w_{ij}x_i x_j .
$$

Indeed the diagonal of a one-body term is linear in
occupations. The occupied contraction and the product of
traces in the normal ordered interaction are at most
quadratic. Each bit squares to itself. Subtract the ordinary
word to remove the constant. The field-only cost cancels
between the arms. The remaining matter-field term is linear
in the changed trace at A. Repeat each nonzero-residue
comparison with an extra circulation of magnitude three
through A on the pentagon avoiding H. The price is even
and the two field shares at A are now in ratio 1 to 3.
For the two signed readings $d_0,d_1$, the field-independent
difference is $(3d_0-d_1)/2$. For zero residue use $d_0$.

### Why two settings matter

The [design](design.py) enumerates changes of two, four or
six bits. Within residues $0,-3,3$ compare to the ordinary
word or the first allowed two-bit word. Select independent
rows of the differences of the 210 monomials by elimination
modulo 7919. For the selected integer matrix $A_*$ the code
verifies the integer identity $N A_*=2184 I$. The numerical
inverse only proposes $N$. The integer check establishes that
the measurements determine every coefficient. The reader
needs 186 ordinary differences and 24 comparisons at two
field settings each, 234 settings in all.

The first 208 rows conserve the integer $Q$ at A. Both $Q$
and $Q^2$ belong to the quadratic class. Their coefficients
are independent and invisible in these rows. Since those
rows are independent, this is the entire ambiguity for that
local comparison. The last two differences have charge
changes $-3\to10$ and $3\to-10$. Their responses to
$Q,Q^2$ are respectively $(13,91)$ and $(-13,91)$.
These rows separate both contributions. A local $Q^2$
term can affect a transfer between homes. The two-dimensional
ambiguity applies only to the 208 fixed-charge settings.

An integer-conserving controller cannot supply the last
two rotations on its own. If an external register balances
the charge, a common added energy $\nu Q$ for system and
register cancels again. A reference with a known energy
response or the supplied cyclic instrument is essential.
The [Phase Ledger register](../../../../../../phase_ledger/law.py)
agrees on the five charge labels after the [slot map](../../../BALANCED.md).
Its seam transfers conserve integer charge. That map does
not supply this cyclic reference.

## 3 · Observable records and falsification

Prepare an equal superposition in the ordered pair of words.
At the booked exposure read the $X$ or $-Y$ sign in that
pair, with zero outside it. Use independent preparations.
The diagonal instrument gives the cosine and sine of the
work difference times the exposure. With phase error
intervals the [reader](reader.py) applies $N/2184$ to the
centres and $|N|/2184$ to the radii, with a rounding allowance.

The [experiment](experiment.py) checks the first-turn
condition and uses the [phase protocol](../CLOCKS.md) through
$2^{20}$ ticks at absolute score error 0.02. It also
withholds 31 neutral words with eight to twenty changed
bits and reads their first phase at a quarter tick.
Including all six directions in the triangle gives 12390
signed means. Hoeffding's inequality gives 73615 independent
repetitions per mean for joint risk 0.01 per comparison
set. The calculated single-mode intervals have width below
$7\cdot10^{-6}$ radians per tick on Levels 1 through 4.

For an unfiltered release of the local superpositions the
initial slope of the second sign is the same diagonal
difference. In the commutator the two off-diagonal entries
cancel. Use the ten forward shifts from the clock protocol,
each step $1/(2500n)$ of A's tick on a sphere with $n$
homes. The same norm bound $800n$ gives an angle bound
0.008 per shift. The report propagates the interpolation
and score errors through the inverse. The score precision
$10^{-20}$ makes direct sampling impractical. This is an
error estimate for possible observations. The calculation
does not generate a trace of full unfiltered dynamics.

The [tests](test_individual.py) independently project the
occupied Wilson blocks, change the linear and quadratic
charge costs, alter all 210 coefficients, and remove a
required reading. A higher-order interaction can pass every
training setting and miss a withheld word. The
[three-pair controls](test_triangle.py) vary the endpoint
costs independently and invalidate a mismatched path and
an inconsistent field price. The tests use calculated
probabilities on deposited wiring. No Collider outcomes
for this law are assumed.
