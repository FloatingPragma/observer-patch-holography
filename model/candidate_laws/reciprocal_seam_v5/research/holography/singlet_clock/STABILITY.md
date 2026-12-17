# Do the four frequencies identify a stable particle?

**2a · The charge records require a contribution from all four
lines.** A release wholly within those lines can never become
two independent colour groups on the free nine-home guide.
But none of our sharp launches is such a preparation. Even
with arbitrary internal colours, a launch at one charge layout
has less than 23% of its weight there. Repeating the free list
cannot increase that weight.

[Registered experiment](PLAN.md) · [Clock records](CLOCK.md) ·
[Calculation](band.py) · [Scores and bounds](stability.json) ·
[Checks](test_band.py)

## What the spectral clock sees

Use the [same four settings, origins and clock](CLOCK_PLAN.md).
Call the span of the four lowest stationary price lines the
band. Each line is a recurring pattern of the **whole** list.
Propagate it by the first one, two or three matchings to ask
about intermediate stops. At any of the four stops the band
has dimension four. Its weight is conserved through every list.

| Offset | Minimum weight from the records | Weight in the signed mixture | Maximum at one sharp layout | Minimum deficit for a product |
|---|---:|---:|---:|---:|
| 0 | .0182 | .02878 | .229 | .0108 |
| 1 | .0226 | .02680 | .148 | .0125 |
| 2 | .0265 | .03098 | .172 | .0126 |
| 3 | .0216 | .03496 | .229 | .0108 |

The first two columns concern the *effective* singlet mixture
from [five separate sharp settings](README.md). These are
not fractions of trials tagged as singlets. Suppose a positive
singlet density $\rho$ reproduces the readings. The modulus of
each filtered coefficient minus the [error radius](CLOCK.md)
bounds $|\rho_{ij} Q_{ji}|$ from below. Here $Q$ is the
registered lower detector and the filter gain is at most one.
The leakage bound still works with density norm one instead
of $1/\sqrt5$. Add $10^{-6}$ to the computed detector modulus
for the eigenvector error before dividing. Positivity gives
$\rho_{ii}+\rho_{jj}\ge2|\rho_{ij}|$. Add the disjoint pairs
01 and 23 to obtain the first column. Both pairs are resolved.
The second column uses the projector on the launch layout
divided by five.

For the third column take the five by four block $Z_l$ of
the band columns at each layout $l$. The maximum squared
singular value over layouts and stops bounds the band weight
from a single layout by reciprocity of the two projections.
The bound also applies to a classical mixture of layouts.
In a sharp colour word the singlet projection has squared norm
$5/90$ for balanced colours and zero otherwise. The 90 diagonal
entries agree by permutation symmetry. Thus no sharp word in
the experiment can exceed $.229/18<.01273$ in the band.
Even a pure band preparation needs at least five layouts in
its support.

## Which products are excluded?

A product at a given layout splits the six ordered positive
ranks into any two nonempty parts. Each part can have arbitrary
internal correlations. Allow another partition at every layout,
arbitrary coherent layout amplitudes and mixtures of such
preparations. This includes all 31 unordered cuts, with no
required spatial ordering of the fragments.

A normalized singlet on six ranks has squared overlap with a
product across a fixed cut at most its largest squared Schmidt
coefficient. If this exceeds a half, the leading vector on each
side is unique up to phase and spans an invariant line under
the common colour rotations. Such a line is fixed pointwise.
Indeed an action on one dimension kills commutators, and the
traceless skew-Hermitian generators are spanned by commutators.
The group is connected. Diagonal rotations then require equal
multiplicities on each side. Each side must have three ranks
and the only invariant there is the [alternating
determinant](README.md). Consequently it suffices to check
the ten products of two determinants and a ceiling of one half
for all remaining possibilities.

For each layout take $w_l$ to be the larger of one half and
the largest squared projection of those ten products into the
column space of $Z_l$. With $a$ a unit four-vector the sum of
the best squared product overlaps across layouts is at most
$\sum_l w_l\|Z_l a\|^2$. This follows by Cauchy over the
layout amplitudes. The minimum eigenvalue of

$$
 \sum_l(1-w_l)Z_l^*Z_l
$$

therefore bounds the deficit from one for every such product.
The same bound constrains weight in the band for any product
input, by maximizing the overlap over $a$. Mixtures follow
by linearity. The code checks $Z_l^*(w_l I-dd^*)Z_l$ directly
for all ten determinant products $d$ to $10^{-12}$ per
layout. With the [column errors](CLOCK.md) and $10^{-9}$
prefix allowance the deficit changes by less than $10^{-5}$.
The fourth column rounds down. A deficit of .01 holds at
every stop, at any age, including mixtures over split times.

## A test that would distinguish the preparations

Ask for the joint layout after a delay given by the sum of
twelve uniforms on 0 through $2^{18}-1$ lists. Score the
three negative seats by their lexicographic index among the
84 triples. The [four score vectors](stability.json) use
units of $10^{-5}$. A linear program chose scores from −1 to
1 for high contrast. The verification just evaluates them.
Let $T$ be .28722, .21070, .30594 or .18439 respectively.

On the singlet, the mean score lies within .00002 of $T$
on the band and is at most $T-.25+.00002$ on its orthogonal
complement. The diagonal part follows from the stationary
layout probabilities. The off-diagonal terms have absolute
sum after averaging below $10^{-8}$ by the [same delay
bound](CLOCK.md), using chord .00007, density norm at most
one and score norm at most $\sqrt{420}$ in Frobenius norm.
The .00002 allowance includes rounding and column error.

For a new preparation of unknown colour use the [two balance
checks](../../../openwave/row_13/COLOUR_GUARD.md) on matched
copies. The six positive ranks and all colour permutations are
unchanged by replacing weak labels with lowers. Each positive
swap commutes with both balance projections. A move past a
lower preserves rank order. Thus the same six-rank integer
certificate bounds the weight $r$ outside the singlet by
$W/.4$, with $W$ the sum of balance failure probabilities.
Charge scores have no cross terms between the singlet and
its complement.

A product at any earlier stop has band weight at most .99.
It therefore gives mean score at most
$T-.25\cdot .01+1.25r+.00002$, allowing the entire nonsinglet
part to score one. Upper confidence bound $W\le .0002$ and
lower confidence bound on the score above $T-.001$ would
exclude all those products. The effective sharp mixture
scores **below −.29** at all four settings. A separate
[preparation with local meters](PREPARE.md) passes the test
after selection.

## Can charge read the colour comparison?

At a fixed sharp layout there are five colour components in
the singlet. For each of the 84 possible final layouts take
the block $B$ of the propagator from that input. Its effect is
$B^*B$. At four lists the 84 vectorized effects have smallest
singular value above .00124 at every input and offset. Hence
two singlet densities with layout laws within Euclidean error
$e$ differ by at most $e/.00124$ in Frobenius norm. At three
lists four inputs per offset fail the $10^{-8}$ sensitivity
test. At the least sensitive four-list input for each setting,
a supplied pure test vector propagated on all 7,560 balanced
words is recovered from its exact joint layout probabilities
to $10^{-9}$. This calibration uses many copies. An individual
charge outcome does not read a colour vector.

## Opening the guide

Remove one exchange while keeping the field price and the
original four stops. For an alternating triple on each side
the cut can follow 3, 4, 5 or 6 seats. The restricted release
stays in that subspace. The smallest stationary price over
those divisions exceeds 4.996 at all offsets. The fourth
uncut price stays below 4.56. However, with two positives
and one lower on the first three seats, the two sides can
jointly form a singlet without either being a singlet. At
that cut a stationary price below 2.287 exists at **every**
offset. The compressed sweeps have phase separations above
.001 for the tested minima. The [residual calculation](CLOCK.md)
allows .00001 per price here.

**2b · Physical interpretation.** The comparison rules out
a specified loss of colour correlations in a recurring
component on the unbroken guide. Correlated fragments can
separate. A lower price under changed contacts is compatible
with this exclusion. The observations do not establish spatial
binding, a free trajectory in three dimensions or an electron.

To regenerate the scores and bounds after the [clock
records](CLOCK.md), run

```sh
python -m model.candidate_laws.reciprocal_seam_v5.research.holography.singlet_clock.band
```
