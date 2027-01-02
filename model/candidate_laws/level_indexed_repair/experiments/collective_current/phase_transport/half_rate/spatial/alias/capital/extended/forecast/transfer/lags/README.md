# Can the two neighbour comparisons predict the outer pair?

**2a · OW-03 and OW-30 · Retrospective.** In the free copies the outer
readers disagree **16 times in 32**. After one grant on the right they
disagree **32 times in 32**. Every single-reader count and both complete
neighbour tables agree across these two experiments. The difference
tests whether one positive transfer can describe these comparisons.

## Holding out the outer comparison

Take the [grant experiment](../README.md). Left, middle and right are
65266, 65180, 64128 on bounded Level 202 and 1576, 2034, 2018 on complete
Level 5. At each reader record +1 when its companion pays alongside the
clock payer and −1 otherwise. Include the first intervening intake after
the appointment and the following primary intake. Each of the 16 launches
contributes both triples, matched by intake label. No simultaneous arrival
or common duration is assumed.

| Funding | Left–middle disagreements | Middle–right | Left–right held out |
|---|---:|---:|---:|
| None | 16 | 16 | 16 |
| Left B | 32 | 16 | 16 |
| Right B | 16 | 16 | 32 |

The same table holds **separately** at both appointments on both mountings
and scans. In the first and last rows each ordered neighbour pair occurs
eight times per edge. The pooling matters. Knowing which intake was chosen
would already distinguish the right-hand marginal. These are laboratory
weights over matched copies and marks.

Test the supplied ordering left → middle → right as equal steps of a
stationary comparison. For a positive self-adjoint contraction the sign
products at separation $d$ have the form
$C_d=\int_0^1\lambda^d\,d\mu(\lambda)$, with nonnegative weights.
This gives both site and link reflection positivity at two-point level.
In either candidate row $C_0=1$ and $C_1=0$, so **all weight must lie at
zero**, predicting $C_2=0$. The mean squared sign difference divided by
four is $(1-C_d)/2$, hence the prediction of 16 outer disagreements.

* The free triples are uniform over all eight possibilities. Independent
  fair signs give an extension with the predicted projection onto
  constants. There is no resolved positive decay rate. In fact a transfer
  $\exp(-aH)$ with finite energies and finite positive step cannot have
  exact zero weight-averaged eigenvalue on a unit vector.
* With the right grant the measured $C_2=-1$ violates even site reflection
  positivity for equal signs under reflection. Reversing a detector's
  polarity leaves $C_1=0$ and $|C_2|=1$, still impossible for a positive
  contraction. A stationary classical alternative takes two independent
  fair signs and repeats them followed by their negatives. It fits the
  right-grant triples exactly.
* With the left grant the two neighbour comparisons already differ.
  The original three-reader order need not be homogeneous in a driven
  experiment. The test establishes no spatial metric or physical
  propagation along that order.

## Why a different squared imbalance cannot give a decay in time

Now use **all 64** [free preparations](../../../../../../../independent_time/README.md)
per mounting and scan. Write $X_j$ for the triple at mark $j$ starting at
the first primary. Every triple repeats four marks later throughout the
enrolled window. Both $(X_0,X_1)$ and $(X_0,X_2)$ range over **all 64
ordered pairs** of triples.

Let $F_j=f(X_j)$ be any fixed real reading, including a nonlinear function
of the disagreements. Give every preparation positive weight. Suppose
the recorded products $\langle F_i F_j\rangle$ are exactly stationary
with a positive contraction representation on these marks. Then
$C_4=C_0$ forces all spectral weight to lie at one. So
$\langle(F_1-F_0)^2\rangle=0$. Full pair coverage forces $f$ to be
constant. On primary marks alone the same proof uses the two-step return
and $(X_0,X_2)$. Thus neither convention yields any nonconstant such
instantaneous reading.

This excludes an interpretation of these exact tables. Real-time
oscillations, additional contacts, memory, finite noisy samples and
[averaging at chosen depths](../../../../../../../../../lattice_comparison/rim/positive/README.md)
ask different questions. Run `python3 -IBS read.py` here for the archive,
contact and table checks.
