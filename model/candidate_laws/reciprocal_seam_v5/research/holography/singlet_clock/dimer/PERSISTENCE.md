# Can the marks arrive together and stay close at each stop?

**2a · The distinction changes the attainable probability.**
On the Level 202 path with the deposited fields the
[launch designed for arrival](TREES.md#varying-every-source-amplitude-on-the-line)
gives a joint reply on 80.72% of copies at count 44.
At count 32 the two readings are within three links on
only 26.34% of copies. Choosing another input raises
the smallest success rate across the stops to 58.23%.
The best probability of an unbroken sequence of recorded
successes on one copy is 10.86% with the binary meter
specified below.

[Two instruments](persistence.py) · [Probabilities](persistence.json)
· [Whole-sector verification](test_persistence.py)

Use the [same Level 202 enrollment and reference links](TREES.md#what-changes-in-the-experiment).
Allow all inputs of the negative and vacancy among neutral
singles, both marks on the first eight seats. Use the fixed
exterior in each setting. All 56 placements and arbitrary
coherences are available at release. The detector asks
on every home count including waits from release at zero.
After eleven lists, count 44 on the line or 55 with side
contacts, both readings must be in the region from seat
8 onwards and within three active links. At earlier counts
ask only for separation at most three.

* **Free.** Prepare fresh copies for every stop. Choose a
  single input that maximizes the smallest success probability
  over all stops. No earlier detector acts on a given copy.
* **Monitored.** On the same copy at each count record just
  the binary answer. Supply an ideal projective comparison
  preserving coherences within the two outcomes. Optimize
  the probability of yes throughout. This supplied instrument
  differs from recording the full placement then discarding
  it. It changes the subsequent release.

| Tree | Link setting | Best free minimum | Best monitored | Monitored with free input |
|---|---|---:|---:|---:|
| Line | alternating | .913784 | .440935 | .373432 |
| Line | deposited | .582342 | .108569 | .013826 |
| Line | zero | .640768 | .116293 | .017936 |
| Line | price removed | .918558 | .445852 | .381007 |
| Sides | alternating | .321966 | .021064 | .001182 |
| Sides | deposited | .171615 | .016369 | .001271 |
| Sides | zero | .244910 | .019114 | .001333 |
| Sides | price removed | .320767 | .021938 | .001228 |

These are calculated response probabilities on supplied
inputs to within .00001. They have no sampling uncertainty.
The last column uses the particular free input in the
calculation. Opening the side contacts reduces even the
best free minimum below .33 in all four settings. No
trajectory is inferred from successive questions on
independent copies.

## How to verify the extrema

Call the map from the sender to count $t$ without questions
$B_t$ and the success projector $P_t$. For the free test
form $E_t=B_t^*P_t B_t$. For any nonnegative weights
summing to one and any density matrix $\rho$ on the sender,

$$
\min_t {\rm tr}(\rho E_t)
\le {\rm tr}\left(\rho\sum_t w_t E_t\right)
\le \lambda_{\max}\left(\sum_t w_t E_t\right).
$$

To find good weights, minimize the right hand side on the
simplex. At a simple largest eigenvalue its derivative in
each weight is the corresponding success probability for
a leading vector. The [calculation](persistence.py) gives
the weights in billionths and normalizes their sum. For
deposited fields on the line only counts 20, 24, 28, 32,
36 and 44 have weight. With the sides open the final count
alone suffices. No optimality assumption about the weights
or the numerical search is needed. Take the leading vector
of the weighted sum and check **every** count. Its smallest
rate lies within .000001 of the upper bound in all eight
comparisons. The result also bounds mixed inputs and inputs
with an untouched reference.

For the monitored test apply $P_t$ after each step without
renormalizing and include the opening projection. If the
resulting map is $V$, the largest eigenvalue of $V^*V$
gives the best all-yes probability. The maximum is over
the same input space, with no feedback during flight.
The argument only uses ordinary binary outcomes and the
specified action of the instrument on unmeasured alternatives.

Both calculations check the matching entries with the
[price and sparsity bounds](TREES.md#numerical-allowance-for-the-upper-bounds).
There are at most 55 steps on 56 input columns. A projection
is a contraction. The Frobenius error from propagation is
below $10^{-7}$, using $\sqrt{56}((1+2\,10^{-10})^{55}-1)$.
A Gram matrix changes by at most twice this plus its
square since the exact map has norm at most one. For the
remaining products, dot products have length at most 650
with column norms below two and sums use at most 56 terms.
Allow $10^{-7}$ in operator norm for their rounding by
the absolute product bound. The numerical eigenbasis
$Q$ has orthogonality error below $10^{-10}$ in Frobenius
norm and $\|H Q-QD\|_F<10^{-10}$ for each reported matrix
$H$ and diagonal $D$. Thus $Q$ is invertible and conjugation
gives $D$ plus a perturbation of norm below $2\,10^{-10}$.
Every eigenvalue lies within this distance of the diagonal
spectrum. Direct rates on the normalized trial supply the
lower bounds. The checks independently exponentiate each
whole matching on both deposited trees and compare all
free effects and the monitored success effect.

With [the module prefix](README.md#reproduce) run
`python -m "$m.persistence"`.
