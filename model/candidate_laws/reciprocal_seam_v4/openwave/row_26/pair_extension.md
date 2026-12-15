# Which local source is fixed by the wave readings?

**The wave charge and two conservation checks fix all six local mean scores in the class below.** The result covers arbitrary three-colour inputs. It requires a linear colour-invariant rule with a zero blank, identical roles on each interior triple and separate two-holder end readings. The instrument, its outcome distribution and the interpretation as metric work remain to be identified independently.

[Six-station wave](pair_ruler.md) · [Numerical comparisons](test_pair_extension.py) · [Exact rank and transport](test_pair_extension_rank.py) · [Three-colour detector](pair_triple.md) · [Pressure and flux](pair_pressure.md)

## 2a · What is being tested?

Use 288–291–290–481–483–480, Level 4, seed 2026120113, release `20261203-electric-seams-v1`, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. Use the same held exterior, equal-charge colours, comparison at each continuing record including waits, and subtraction of common electric terms as in the [impulse experiment](pair_ruler.md). Number sites 0 through 5. A turns 12,34 and B turns 01,23,45. All probabilities are calculated follow-ups. Assume the following properties of a proposed site reading.

* Its mean is linear in the preparation, with one fixed Hermitian observable for each site and upcoming layer. It is unchanged by a common unitary rotation of all three colours. Each site reads zero on the all-1 blank.
* Each interior reading uses only the colours of the active neighbour, the holder and the other neighbour, in that order. All four interiors use the **same function of these roles**, including when the active neighbour is on the other side. At each end allow an independent two-holder reading. Allow all these functions to differ between origins A and B.
* The sum on marker launches agrees with the [impulse charge](pair_ruler.md#which-conservation-law-does-the-experiment-test) in its stated units at each origin. The sum is unchanged through A on the two three-colour tests below.

These hypotheses do not prescribe positivity, a sitewise trace, pressure, the division of a contact price, or an equation of state. They do exclude location tags, different gains at different interior sites, extra history, electrical contributions and observations that depend on a fourth colour holder.

## The result

On a pair write S for exchange, P=(I−S)/2 and T=I−(1+i)P. At an interior holder let a be its active link and b its other link. The unique readings are

    q_end = 2 P_adjacent,         q_interior = P_a + 2 T_a† P_b T_a.

For a terminal comparison, the odd mean is 1−2 Pr(same colour) in a uniformly shared choice of the four bases. Use fresh copies and an isolated turn for the second term. This is a supplied analyser. [Three stop times](one_visit.md#the-score-without-stationarity) give a route using live matchings at A. The [local transport calculation](source_transport.md) and the [permutation identity](test_pair_extension_rank.py) verify that this choice conserves the sum at both origins on **every** colour input. The [charge identity](test_pair_noether.py) supplies the required sum for the marker. The following argument proves uniqueness.

## 1 · Six scalar checks at each origin

A colour-invariant observable on three holders is a combination of their six permutations. Here is a direct justification. Commutation with all common unitary rotations implies commutation with their infinitesimal generators, hence by complex linearity with the generators of all common invertible complex changes and their exponentials. Diagonal phase rotations force the image of the word 123 to be a combination of its permutations. Subtract that linear combination of permutation operators. The remainder kills every tensor of three linearly independent vectors by common invertible changes, and hence every product by continuity. The same argument works for two holders.

On a triple containing the marker, the local all-equal zero makes the constant marker vector null. Outside the triple the reading vanishes. A Hermitian form on the remaining two dimensions is a quadratic form in the differences from the central amplitude to the active and idle amplitudes. This gives two real square coefficients and a complex cross coefficient. Each end has a single square coefficient. On a path all five successive amplitude differences can be varied independently. Each cross coefficient appears at a unique centre. The squares of the two kinds of interior edges each occur twice with equal coefficients. Subtracting the interior contributions fixes the ends.

In detail, let Pⱼ here denote the unnormalized **prefix vector** e₀+…+eⱼ and launch each indicated vector divided by its norm. Multiply the answer by the squared norm shown. The impulse columns fix both ordered two-step operators F. The prediction is 2‖u‖²−2 Re[(1−i)u†Fu].

| Vector | Norm squared | A next | B next |
|---|---:|---:|---:|
| P₀ | 1 | 2 | 2 |
| P₁ | 2 | 2 | 2 |
| P₂ | 3 | 2 | 2 |
| P₄ | 5 | 2 | 2 |
| P₁+P₂ | 9 | 5 | 5 |
| P₁+iP₂ | 5 | 5 | 3 |

The first four rows isolate individual squared differences. The last two isolate the real and imaginary parts of the cross term. These six independent real numbers per origin are sufficient. The [calculation](test_pair_extension.py) checks both the wave prediction and a separate full-colour simulation of the local comparisons. The exact [linear systems](test_pair_extension_rank.py) have rank nine out of ten per origin, counting the three blank conditions.

## Two product preparations fix the remaining part

The only permutation combination invisible to the marker on a triple is a multiple of the alternating projector. To see this, annihilating all three positions of the marker makes the two coefficients for permutations mapping each given position to each other cancel. Their signs must alternate under every transposition. No such freedom remains on a pair.

Thus the difference between any two total assignments is λ times the sum B₃ of the four consecutive alternating projectors, with independent λ before and after A. For the two rows below the holders put down the indicated colours in order. On separate copies stop either immediately or after the single A visit. Compare the [alternating probabilities](pair_triple.md) and the direct site readings.

| Colours | B₃ before | B₃ after | q before | q after |
|---|---:|---:|---|---|
| 121131 | 0 | 1/6 | (1,1,1,1,1,1) | (½,1½,1,1,1½,½) |
| 123111 | 1/3 | 1/3 | (1,1½,1½,1,0,0) | (1,1½,1½,1,0,0) |

The calculated sums for the supplied analyser stay at 6 and 5 respectively. Conservation as a requirement on an unknown physical source remains a hypothesis. Conservation on the first row forces λ after A to vanish. The second forces the other coefficient to vanish. This proves the full local result even for mixtures and arbitrary entangled inputs on these six holders. If the marker calibration and the B₃ matrix are exact and the two conservation residuals have absolute error at most ε, the bounds on the two coefficients are 6ε after and 9ε before. This does not cover uncertainty in the other inputs.

**Why the local rule matters.** At A give 291 the additional odd rate of link 12 and subtract it at 290. Mirror this change at 483 and 481 on 34. All four scores remain positive semidefinite, totals are unchanged and the arrangement respects global reflection. Yet the middle-minus-dephased central derivative vanishes at this origin. This alternative treats the same roles near and far from an end differently. [A wider detector](pair_stress.md) admits a further ambiguity.

## 2b · The next physical premise

The same total and two local checks determine the score in this class without presuming a local gravitational trace. [Local momentum, pressure and the trace](pair_pressure.md) then follow with additional balance, symmetry and boundary assumptions. In particular the centre responds twice as strongly on inner as on middle in the registered score units. To identify that ratio with gravitational work, the variation of **proper** duration measured by the same observers must couple to this local reading with those support and symmetry properties. An imposed gate duration alone cannot verify that premise. Nor does this extension make the two-step marker polynomial correct on general inputs. The [three-marker control](pair_ruler.md) still fails that formula.
