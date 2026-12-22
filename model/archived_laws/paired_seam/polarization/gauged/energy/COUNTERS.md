# Does the preparation survive the change of law?

The [source experiment](README.md) prepares counter two. With
the new interaction on the full register, that uniform sector
cannot minimize the energy on any of the four complete spheres.
The effect is large enough for a local test.

Choose a home uniformly at random after preparation. Have that
observer record the absolute counter value. On independent
preparations in the half-filled sector with mean energy within
0.05 per home of its minimum, the [comparison](order.py) gives
the following lower bounds on the chance of a match.

| Level | Homes | Match three at $\lambda=1/256$ | Match two at $\lambda=1/4096$ |
| --- | ---: | ---: | ---: |
| 1 | 80 | 0.564 | 0.559 |
| 2 | 320 | 0.560 | 0.534 |
| 3 | 1280 | 0.555 | 0.515 |
| 4 | 5120 | 0.553 | 0.508 |

The two predictions exclude one another on this observable.
Only one magnitude can have probability above half. The bounds
concern a sampled home and allow correlated counter records.
They leave the sign, the exact minimizer and the law of a random
initialization open. A low-energy preparation and the ability
to read a counter are hypotheses. No cooling procedure for this
interaction has been established. A sufficient independent
sample size for error $e$ in the match frequency at risk $\alpha$
is $\lceil\log(2/\alpha)/(2e^2)\rceil$.

## 1 · Fixing the rule beyond the few occupied modes

Use all twenty modes per home with two occupations per component
per home **on average**. Restrict to Gauss and allow all counter
profiles, link fluctuations and spin states. Use the electric
axis and unit prices. Extend the pair sum by normal ordering
with respect to empty matter modes. This choice fixes how two
occupations of the same component interact.

Let $k_x$ be the direct sum of the split one-body terms and
$K_x=J(k_x)$ their second quantization. Let $E_x$ be the sum of
half electric prices and $B_x$ the shared face terms with the
constant removed as in the source experiment. The change is

$$
 -\frac{\lambda}{2}\sum_{xy}G_{xy}
 \left(K_xK_y-J(k_xk_y)+\{K_x,E_y+B_y\}\right).
$$

The subtraction removes a particle's product with itself by the
fermion anticommutation relations. Connection and counter labels
commute in these matter terms. When at most one occupation of each
component is present only distinct components contribute to the
matter product. This recovers exactly the law used for release.
Keep the positive face cost, including its constant, in $H_0$.

## 2 · An upper bound from one preparation

Choose a uniform positive counter $r$ and the electric word zero.
Fill negative $X$ for both spins of every component at every
home. This satisfies Gauss. The comparison cost between counters
vanishes. Let $P$ project on the occupied one-body orbitals.
The transport contains $Z$, so $P k_x P$ has support only at $x$
and eigenvalues $-4r$ six times and $-6r$ four times there,
independently of the connection. In particular its trace is
$-48r$. The mean electric cross term vanishes since the electric
price annihilates this preparation. The mean magnetic cross term
vanishes by averaging the constant matter trace against each
nontrivial loop character.

The mean normal ordered product in the filled word is

$$
 \operatorname{tr}(Pk_x)\operatorname{tr}(Pk_y)
 -\operatorname{tr}(Pk_xPk_y).
$$

The second term is zero off site and $240r^2$ on site. Since $G$
has row sum two and unit diagonal, the trial energy per home is

$$
 U_r=12r^2-48r+\#\mathrm{faces}/n-2184\lambda r^2 .
$$

Thus stronger coupling rewards the large negative local matter
energies in a filled preparation through their products. The
counter cost alone no longer fixes the ordering.

## 3 · A lower bound allowing arbitrary profiles

Let $v_x$ be the mean of the two spin diagonals of $T^2$ at $x$.
This sum of squared row lengths is unchanged by the gauge phases.
For a given counter magnitude $a$ at home $x$ put

$$
 R_x(a)=6\sqrt{16a^2+v_x}+4\sqrt{36a^2+v_x}.
$$

Then $\|K_x\|\le R_x(a)$ on this counter block. Indeed $k_x$ has
trace zero by its parity matrices. The norm on exterior space
is at most half the trace norm on one-body space. Splitting
$k_x$ into its two adjoint halves bounds that trace norm by the
sum of the lengths of the incident one-body rows at $x$. Each
squared length is the transport row length squared plus the
squared on-site mixing since the parity entries are disjoint.
Average the two spin lengths by concavity. These estimates hold
on every connection, including nonuniform counters elsewhere.

Three facts control the interaction without assuming a product
preparation.

1. The cubic graph has $0\le G\le2I$. Thus
   $\sum G_{xy}J(k_x k_y)\ge0$ by factoring $G$ into squares,
   and $\sum G_{xy}K_xK_y\le2\sum K_x^2$. The positive contact
   repair can also be dropped in a lower bound, even though it
   mixes counter words.
2. Each home meets three faces of length at least five. Hence
   $\|B_x\|\le3/5$. It commutes with the matter operators in
   the connection basis. The face cross term costs at most
   $1.2\lambda\sum_x R_x$ in magnitude.
3. Put $D_y=\sum_x G_{yx}K_x$ and
   $e_*=\tfrac32\max_E f(E)$. Then $0\le E_y\le e_*I$.
   For a unit vector $\psi$, the term in the expectation
   $\lambda\Re\langle D_y\psi,E_y\psi\rangle$ is at most
   $\langle E_y\rangle+\lambda^2 e_*\|D_y\psi\|^2/4$.
   This uses Cauchy-Schwarz and $2uv\le u^2+v^2$. Pay the
   first part out of the original electric cost. Use
   $\sum_y D_y^2\le4\sum_x K_x^2$ for the second. This step
   allows the matter hops to change the electric price.

Consequently the mean total energy is at least the expected
sum of local costs

$$
 L_x(a)=12a^2-(1+1.2\lambda)R_x(a)
                 -(\lambda+e_*\lambda^2)R_x(a)^2.
$$

The calculation adds $10^{-8}$ to each squared row average and
to the trial bound and subtracts $10^{-8}$ from the local lower
bound as floating point allowances. At the stronger coupling,
uniform magnitude two costs at least $-93.14$ per home. A
magnitude-three trial costs below $-112.25$. At the weaker
coupling, the magnitude-two trial beats the lower bounds for
each other uniform magnitude.

This gives a separate preparation test. At the stronger coupling,
any protocol starting at most 0.05 per home above minimum and
ending in the uniform positive two sector must increase the mean
energy by more than 19 per home, with the original generator
restored at both ends. This follows by subtracting $-112.25+0.05$
from $-93.14$. The protocol must include any energy carried by
reservoirs or by a selected branch of a measurement.

For the winning trial magnitude $r$, form
$\Delta_x=\min_{a\ne r} L_x(a)-L_x(r)>0$. The expected sum of
these penalties over exceptions is bounded by
$n(U_r+0.05)-\sum_xL_x(r)$. Spend this budget on the smallest
penalties first, allowing a fractional last probability. This
maximizes the possible expected number of exceptions. Subtract
the resulting fraction from one. The [checks](test_order.py)
also use a dual bound with a common price per exception, a small
linear program and explicit spin matrices in a phased connection.

### Can the closed law prepare a uniform counter?

For any signed label $r$, let $\Pi_r$ test whether **every**
home would report $r$. The diagonal counter terms and the whole
new interaction commute with $\Pi_r$. The only terms that mix
profiles have an outer factor $q_x-q_y$ on both sides. They
annihilate the uniform sector from either side. Consequently
$[H,\Pi_r]=0$ and the chance of this joint record is constant
at every delay. For independent uniform draws from the seven
labels the chance of exactly uniform $+r$ or $-r$ for nonzero
$r$ stays $2/7^n$. The same obstruction applies to mixtures
without any initial weight there. This rules out passive
preparation of the exact uniform sector by waiting. It leaves
local order in a nonuniform profile open.

## 4 · Repeat the clock and release tests

The [report](__main__.py) retains the original result and adds
two comparisons selected after this audit. Neither assumes that
a near-minimum word is uniform. Both supply the uniform sector,
then empty the matter modes before making the few-occupation
preparation. This operation and the clocks require a controller.

* At the weaker coupling keep counter two. The charged weak
  preparation reads 23.987 to 24.013 electric steps on the path.
  With the hold on the complete spheres use probability radius
  $10^{-10}$. All four readings include 24. The previous late
  spin appointment loses its success guarantee. The variance
  reading at 0 includes zero at the original path resolution.
* At the original coupling prepare counter three. Multiply the
  short exposure settings by $2/3$ to keep the slope bound. The
  moving path gives 35.998 to 36.002 electric steps and the
  complete spheres with the hold include 36. The independent
  mean after release gives 17.997 to 18.003 transport units.
  The paired majority intervals instead give 18.110 to 18.135.
  Here the port sum gives $M=(12,12,12,18,18)$. Neither value
  of the counter is a measured particle mass.

For the [two-spin test](RELEASE.md) on counter three the previous
appointment also loses its guarantee. A scan of the trial space
in steps of 10000 up to two billion transport units identified
a later comparison at 877090000. Use 70167200000 receiver ticks.
Extend the zero-counter calibration to powers of two through
$2^{36}$ and the last three gates ending at this appointment
with spacing 256. The numerical phase allowance at duration $t$
is $10^{-6}+2\cdot10^{-14}t$ in addition to the residual bound.
At radius 0.02 and joint risk 0.01 this needs 50430 repetitions
per setting for 120 means. The calculated common-home probability
throughout exceeds 0.80. Filtered success exceeds 0.38, with
conditional fidelity above 0.98. The same two-basis test applies.
These estimates require stable ticks and coherence throughout.
The longer delay for the more tightly bound word matters when
judging which signal an observer could actually use.
