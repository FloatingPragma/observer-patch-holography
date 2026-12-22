# Can a diffusing payment give a static field profile?

**Yes.** Release the [single pulse](row_04/README.md) first at 0 and
then, in a fresh preparation, at 13. At 0's next 2,048 ready load
answers count how often 0 holds the pulse. In the first preparation
the expected count is **23.33554 higher**. Repeating the comparison
on the [sequence of holder marks](DISPERSION.md) gives **23.29964**.
The clock correction is the same for all 190 pairs. After this
correction the two receivers together recover the entire table
of [minimum real-flow costs](FIELD.md).

[Calculation](green.py) · [Predictions](green.json). These are
expectations on free continuations with fixed mark counts. The
earlier archive stops on return and does not measure this long
comparison. The detector counts visits. It measures no force.

## 2a · What a receiver adds up

Use single loads, a blank field, upper hands and one spare half.
Let $i$ compare launches at $i$ and $j$. At each of its own ready
load answers count one if its doubled price reads seven, zero
otherwise. Subtract the second total from the first. Include marks
where the partner waits. Begin with the first mark after release.
The launch itself contributes nothing.

**2b.** A second reading follows the pulse. Each holder contributes
its ready load marks while it holds the half. Join the intervals
along the payments and count marks supplied by $i$. The two clocks
share no origin beyond the identified opening event in each trial.
Exchange $i,j$ and repeat with the other receiver. Add the two
mean contrasts, using the same clock convention at both ends.

| Contact distance | Expected excess at 0, holder marks | Expected excess at 0, own marks | Normalized sum from both ends |
| ---: | ---: | ---: | ---: |
| 1 | 12.64838 | 12.66786 | 19/30 |
| 2 | 17.97401 | 18.00170 | 9/10 |
| 3 | 21.30253 | 21.33535 | 16/15 |
| 4 | 22.63394 | 22.66881 | 17/15 |
| 5 | 23.29964 | 23.33554 | 7/6 |

## 1 · The identity behind the two readings

Let $p$ be the empty ready probability and $q=pz$ the holder
probability, with $z=\exp(-1/32)$. Let $L$ be the contact Laplacian,
$J=\mathbf{1}\mathbf{1}^\mathsf T/20$ and $G=L^+$ the inverse on the
mean-zero subspace, zero on constants. The holder transition is
$K=(I+pL/39)^{-1}$. Summing the geometric series separately on
each nonconstant mode gives

$$
\sum_{n=1}^{\infty}(K^n-J)=\frac{39}{p}G .
$$

Hence the reciprocal sum times $p/39$ is
$(e_i-e_j)^\mathsf T G(e_i-e_j)$, exactly the cost of a unit flow
minimizing the sum of squared edge currents with real-valued
currents. Indeed $D^\mathsf T G(e_i-e_j)$ has the required
divergence and is orthogonal to every divergence-free correction.
Counting the initial placement too would add two to the unscaled
sum. An actual integer Duet payment need never divide into fractional
flows.

For the receiver's own marks let $h$ be the vector of mark rates,
$.065q$ at $i$ and $.065p$ elsewhere. Set $H=\mathrm{diag}(h)$,
$m=pq/600$ and $\Pi=\mathbf{1}h^\mathsf T/\sum h$.
Now $K_i=(H+mL)^{-1}H$ and the sum $S_i$ of its positive powers
after subtracting $\Pi$ obeys

$$
mLS_i=H(I-\Pi),\qquad
H(I-\Pi)e_i=.065q\frac{20}{19+z}(e_i-\mathbf{1}/20).
$$

Taking a difference between launches eliminates the unknown constant.
Divide the own-clock reading by $20/(19+z)=1.0015407084$ before the
same normalization. This correction follows from the price response
alone.

**Finite error.** The [gap check](row_04/persistence.py) gives a
nonconstant Laplacian gap above $3/4$. Minimizing the squared distance
from a constant with weights $h$ costs at most $\max(h)$ times its
unweighted cost. Thus the nonconstant contraction of either chain
in its stationary norm is at most
$c=(1+.94(3/4)/39)^{-1}$ since $q>.94$. For one receiver and two
launches the prefactor is at most $\sqrt{2/z}<2$ by the weighted
Cauchy inequality. The omitted contrast is at most
$2c^{2049}/(1-c)<10^{-12}$. The code independently sums the finite
matrices and checks each normalized pair to $10^{-11}$.

## Can the same reading supply two quantum fields?

The [normal translation theorem](../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L1240)
uses two filtered readings with specified ordered spectra. Test the
simplest candidate at a uniform holder mark. With $I_i$ the indicator
of the holder being at $i$, the standardized score
$X=(20I_i-1)/\sqrt{19}$ has

$$
X^2-1=\frac{18}{\sqrt{19}}X,\qquad E[X^4]=343/19 .
$$

Every centred function of this one binary price at one mark is
proportional to $X$. The square and fourth power cannot give two
independent channels. A standard Gaussian would give fourth moment
three. A second home's indicator raises the rank to two, a check
that the comparison can detect independence of directions. Separate
time filters, different instruments and a refinement limit remain
open.

**OW-20, OW-29 and OW-30.** This response is an exact static
comparison on the contact graph. The same calculation gives only
decaying positive-lag modes. A physical potential needs independent
range, charge and force comparisons. A wave claim needs timed phase
and polarization or matter dispersion on that same calibrated
preparation. A static fit alone would miss the diffusion control.
