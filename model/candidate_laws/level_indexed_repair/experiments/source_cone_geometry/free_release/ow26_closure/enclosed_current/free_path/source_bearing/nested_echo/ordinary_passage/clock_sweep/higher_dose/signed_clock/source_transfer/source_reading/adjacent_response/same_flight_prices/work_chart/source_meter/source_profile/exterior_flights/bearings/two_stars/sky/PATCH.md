# What the repeated signals already tell 18 about the work angles

**2a and 2b · Bounded Level 202, seed 1477, q97.** On the first
[paired release](../README.md) the target reaches 18 through
7 on credit 54 or 35 on credit 56. The reference reaches 18
through 9 on credit 58 in both cases. A local comparison of
paid work assigns **a smaller angle to the reference for 35
than for 7**. The order holds for every allowed continuation
of the observed contacts, even if the continuations differ
between the two preparations.

| Directions at 18 | Lower limit on cosine | Upper limit on cosine |
|---|---:|---:|
| 7 and 9 | 0.170 | 0.226 |
| 35 and 9 | 0.228 | 0.270 |
| 7 and 35 | 0.227 | 0.268 |

These strict bounds concern the limiting ordinary work instrument.
They allow a further absolute error of 1/5000 in each entry of
the local symmetric matrix, in the units below. The angular gap
exceeds 0.002 radians since cosine changes by at most the change
in angle in radians. See the [finite purchase plan](PLAN.md)
for the separate test of actual grants.

## What fixes the comparison

Read the [64 repeated pairs](../repeated/README.md) on each source
preparation and the routed replacement. Count a contact only
if payments were recorded **in both directions on every arm**.
Check each issue against its receipt within the same release.
Use the connected component of 18. It has 229 homes, 309
reciprocal pairs and 54 homes with at least one unverified port.
The other homes have all three ports accounted for.

Use ordinary three-door cyclic service on a fixed finite reciprocal
network in which each working component reaches a collector. One
full turn pays each neighbour once. Write $L$ for the resulting
grounded Laplacian, with three on its diagonal and minus one for
each working contact. The [work limit](../../../../../../../../../../../../../../../../../../../../../../transverse_survey/reciprocal_beams/boundary_range/free_return/triangle_clock/resistance/README.md)
is a response to purchases on separate copies of the same opening.
For $q$ grants at $j$, let $H_{ij}$ be additional issues at $i$
divided by $3q$. Subtract the same blank in each column. Put
$b_i=e_i-e_{18}$ for $i$ in the order 7, 35, 9, and $B=(b_7,b_{35},b_9)$.

The symmetric matrix of the finite work angles is
$B^T(H+H^T)B/2$. Its entries are half the sum of the two squared
ranges from 18 less the squared range between the endpoints.
Its limit is $M=B^TL^{-1}B$. Thus the work cosine is
$M_{ij}/\sqrt{M_{ii}M_{jj}}$. This makes a local comparison of
three directions. It imposes no flat embedding of the rest of
the network.

## Why unobserved contacts cannot reverse the order

For any three real coefficients $z$, the quadratic form $z^TMz$
is the maximum of $2(Bz)^Tx-x^TLx$ over working potentials $x$.
The energy counts squared differences along edges, including
each exit to a collector at zero.

* For a lower bound $D$ set every unverified home and every home
  outside the component to zero. All missing edges then have
  zero energy. This also covers a missing link between two
  partially observed homes.
* For an upper bound $N$ keep only the 309 verified pairs.
  Removing the other nonnegative energy terms can only increase
  the maximum. The coefficients of $Bz$ sum to zero, so fixing
  the potential at 18 simply picks an origin.

Consequently $D\preceq M\preceq N$ as quadratic forms. The
[reader](patch.py) computes both matrices with rational elimination
and checks that $D-3I/5000$ is positive definite. Any symmetric
entry error of at most 1/5000 changes a quadratic form by at most
$3\|z\|^2/5000$, so all three directions remain independent.
All three ports at 18 are verified. In both comparisons the
matrices take the all-ones vector to itself because the sum
of the three contrasts is minus the column of the Laplacian at 18.

For $C=(D+N)/2$ and $A=(N-D)/2$, the two form bounds give

$$
 |M_{ij}-C_{ij}|\le\sqrt{A_{ii}A_{jj}}.
$$

Apply the bounds to $e_i+t e_j$ and $e_i-t e_j$, subtract the
two forms and minimize $(A_{ii}+t^2 A_{jj})/(2t)$ over $t>0$.
The script encloses the square roots by integer arithmetic,
widens the numerator and diagonal bounds by 1/5000 and checks
the table by squaring positive quantities.

## What a finite purchase must establish

For two copies buying at $j$ and 18 let $w$ be the difference in
issue counts divided by three. For each directed payment channel
write the count difference as $w_u+\epsilon_{uv}$. At a home $u$
the same starting hand gives either three zero residuals or a
signed permutation of $(2,-1,-1)/3$. If $m$ homes have nonzero
residuals and $k$ final holdings differ by one, then

$$
 |b_i^T H b_j-M_{ij}|\le
 \frac{\sqrt{4m M_{ii}/3}+k M_{ii}}{q}.
$$

Indeed conservation gives $Lw=q b_j+\mathrm{in}(\epsilon)-
\Delta\mathrm{stock}$. Test against $x=L^{-1}b_i$. The residuals
sum to zero at each payer. Hence the incoming term pairs them
with $x_v-x_u$. The directed squared differences sum to at most
twice the energy $M_{ii}$ and the squared residuals sum to $2m/3$.
The potential extrema occur at the two contrast endpoints or
ground. Ground lies between the endpoint values by the maximum
principle on the graph with the collectors joined, so
$|x_u|\le M_{ii}$. This proves the bound and convergence for
each fixed finite network. The size of the network needed to
bound this error need not be the size of the observed patch.
A particular finite budget need not meet the conservative
1/5000 tolerance.

The angle changes here because the **arrival contact** changes.
On an unchanged full network the limiting ruler itself stays
the same. A physical interpretation requires separate evidence
that the signal is light, that the work directions calibrate
optical bearings and that the same source predicts the timing
comparison. Run **python3 -IBS patch.py** here to check the
[archive](../repeated/books.json.gz) and the bounds.
