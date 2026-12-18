# Can a vacancy move and leave its original home unchanged?

Yes, in a controlled comparison. After a [charged transfer](../ROUTES.md)
from A to B, put five units of circulation around the pentagon
from 0 to A. This preserves every charge. On each of the four
spheres the witnesses predict a time on the clock of 0 when
the vacancy reaches 0 with A restored with probability above
0.66. With no circulation or the opposite orientation, even
counting both possible final parities, the probability is below
0.12 over the same time range. Both bounds count every failed
spectator check against a successful arrival.

At the first short exposure the answer is different. A
transfer leaving **changed** parity at A is much more likely
than restoration. This distinction also holds for a single
very short unfiltered exposure. These tests concern the first
contact. In a [five-home comparison](ring/README.md) the
observers also leave the entire loop free and predict a
match two contacts away. Both comparisons use frequent
checks of the surroundings.

Run the [settling report](../README.md) and read the movement
entry for each preparation. It includes the path standards,
loop, clock settings and individual uncertainty bounds. The
[experiment](experiment.py) computes probabilities. No Collider
observations of this law enter.

## What the two observers read

Use the short route A to H to B from the hexagon, with the
vacancy on the first spin of the charged weak component at A
and the double occupation on the second spin at B. The ring
through 0 and A avoiding H is a pentagon. On Level 1 it is
$(0,16,12,8,4)$. Give each oriented link around it the same
residue $u=0,5,-5$ in separate preparations. Each observer
can verify the electric word at its own contacts.

Leave both parities of the selected spin at 0 and A unmeasured
along with the single link between them. Check the original
readings on all other modes and links. Unchanged spectators,
number and Gauss restrict the surviving space to four words.

| Occupied at 0 | Occupied at A | Flux from 0 to A | Outcome |
| --- | --- | --- | --- |
| Ordinary | Empty | $u$ | Stayed |
| Opposite | Empty | $u$ | Turned |
| Empty | Ordinary | $u+p$ | Restored |
| Empty | Opposite | $u+p$ | Changed |

Use residues modulo 13. The ordinary launch is the first row.
Either occupied mode at 0 can interfere with either at A during
the exposure. Resolving one of them prematurely would remove
a path. Retain all failed comparisons. The [count reader](experiment.py)
checks the final occupations and both signed copies of the flux.

## Four amplitudes from the same interaction

Use $M$ for the selected mixing, $S$ for the sum on a home,
$W$ for the squared spin-preserving hop, and $L_x$ for the
signed Wilson diagonal at the selected spin. Let $f$ be the
price of the path residue $p$, $F$ the price of $u$ and
$\delta$ the price of $u+p$ minus $F$. For the electric assignment
$p=3$, $5+3=-5$ modulo 13. Thus the price change vanishes at
$u=5$. Both orientations have the same initial field energy.
Their costs **after** transfer differ.

Write $X$ for the field share after applying $G$ at 0 before
transfer and $Y$ for that at A after transfer. Half shares of
the incident prices give

$$
 X=5F/3+f/6,\qquad Y=5F/3+5f/6+2\delta/3.
$$

Put $C=1+\lambda(2S-4M/3)$ and let $D_x$ be the ordinary
single-reversal cost at $x$ on the settled word. Subtract the
initial mean. The exact compression in table order is

$$
 \begin{pmatrix}
 0&g_0&0&b\\ g_0&z_0&b&0\\
 0&b&d&g_A\\ b&0&g_A&d+z_A
 \end{pmatrix}
$$

with

$$
 \begin{aligned}
 b &= \sqrt W [C-\lambda(X+Y)/2],\\
 (g_0,g_A)&=(L_0(C-\lambda X), L_A(C-\lambda Y)),\\
 (z_0,z_A)&=(D_0,D_A)-2\lambda M(X,Y)
               -\tfrac{2\lambda}{3}(M^2+W)(1,1),\\
 d&=(1+2\lambda S-2\lambda M/3)\delta+2\lambda M f/3 .
 \end{aligned}
$$

To derive it, take the common occupied spectators, omitting
the mobile occupation. Each active home has trace $-S+M$
and one such neighbour. The extra occupation at B is outside
both stars. Thus the direct matter correction gives the
factor $C$ at both ends. In a single substitution the exchange
contraction through an occupied third site cannot connect the
two homes since they have no common neighbour. At either active
home the selected spin has no common spectator and the local
term preserves spin. For opposite parities on one site, two
hops through a spectator preserve parity, giving zero exchange
in that matrix element. The contact hop interchanges parity,
so the direct restored amplitude vanishes to first order.
A common phase choice on both A modes makes the two contact
elements real and equal. The field anticommutator averages the
two profiles on each substitution. A face character changes
other links and drops out.

For a reversal with a vacancy next door, the trace correction
to the ordinary cost is $-2\lambda M^2/3$, and one squared
exchange contribution $2\lambda W/3$ is missing. This gives
the two $z$ entries. Moving the ordinary vacancy leaves its
zero-field cost unchanged. It changes the total link price by
$\delta$. Subtracting the old and new trace times the shared
field gives $d$. The [field calculation](preparation.py)
evaluates both whole profiles. The [independent check](test_movement.py)
polarizes the full occupied determinants at Level 1, including
the relative complex phases.

### What the witnesses need to supply

The [reader](reader.py) uses the two calibrated stars of the
path experiment, its measured endpoint changes and signed
residue, without the two path work measurements. This gives
$M,S,f,\lambda$ in tick units and the ordinary reversal and
transverse coefficients at A. At 0 use its own ordinary reversal.
The equal-mixing comparison against the other weak component
isolates $4\lambda W/3$ in the response.

One further comparison at 0 resolves $L_0$. Use the two
transverse eigenvectors in the [rotated instrument](../COHERENCE.md).
Their splitting is $2L_0[1+\lambda(2S-M)]$. Two more exposures
circulate two or five units on the empty pentagon before reading
the usual local phase. Its decrease is $2\lambda M(5/3)$ times
the corresponding link price. The price at two covers the
shift from $-5$ to $-2$. All these equations use a common local
tick, measuring energy times tick duration and dividing $\lambda$
by it. The price assignments must stay fixed between comparisons.

## What happens at release?

The [forecast](forecast.py) keeps the measurement errors as
intervals. A symmetric matrix with these entries differs from
its midpoint by at most the maximum absolute row sum of the
radii. Call this $\rho$. At $t$ ticks the evolution error in
norm is at most $t\rho$ by integrating the generator difference.

With $n$ homes and $k$ equal steps, the [spectator estimate](../TRANSFER.md)
adds amplitude error at most $20000nT^2/k$ for exposure $T$
in transport units. The same column bound applies to each of
the four determinants. The trace bound, row norms and number
of faces are unchanged. The link price bound covers shifted
words. Sum the four squared column bounds before using the
factor one half in the step estimate. Since $M\ge12$ on both
tested backgrounds the bare reading divided by 24 bounds
the duration of a tick. The computation retains that uncertainty.

* **One readout.** After $1/(32768n)$ of a tick use $k=1$.
  Bound the exponential remainder by half the squared norm
  of the compressed generator times the squared exposure.
  The changed joint probability exceeds 5000 times the upper
  bound on restoration, on the ordinary input with $u=0$.
  The absolute probability is tiny. A supplied calibrated
  subdivision is necessary.
* **One tick.** With $2^{25}$ checks and $u=0$, the changed
  probability exceeds 50 times the restoration bound.
* **Long comparison.** Use $2^{44}$ checks. From the $+5$
  standards choose the nearest integer to $\pi$ divided by
  the lower two-frequency separation. Allow twice $\rho$ in
  the separation by the eigenvalue perturbation bound. Use
  the same appointment for every orientation. The forecast
  covers every integer consistent with calibration.

For the comparison arms the bound covers any starting parity
at 0 and any duration through the last possible appointment.
Let $P$ select the two starting modes, $Q=I-P$, and choose $R$
from two eigenvectors of the midpoint $J$ concentrated at 0.
By inserting $R$ and integrating its commutator,

$$
 \|Qe^{-itJ}P\|\le \|QR\|+\|(I-R)P\|+t\|[J,R]\|.
$$

The code uses Frobenius upper bounds and adds both amplitude
errors. For individual appointments it scales the matrix to
row norm at most $1/8$, uses the degree-18 exponential series,
then squares at most sixteen times. The initial truncation
error is bounded by $e^{1/8}(1/8)^{19}/19!$. The calculation
allows $10^{-7}$ in amplitude for numerical error and checks
against an independent exponential. This is floating-point
verification on the reported matrices.

The electric comparison has the following bounds. Each row
covers both positive couplings at that level.

| Level | Restored at $+5$ at least | Arrival at 0 or $-5$ at most |
| --- | ---: | ---: |
| 1 | 0.665 | 0.012 |
| 2 | 0.811 | 0.021 |
| 3 | 0.909 | 0.048 |
| 4 | 0.903 | 0.118 |

With the global assignment the reversed preparation also
gives restoration above 0.94 at the selected appointment.
Thus the label of the prepared defect and the ordinary
clock cost alone cannot predict this test. The loop response
matters.

At the midpoint between each electric lower bound and the
larger control upper bound the one-sided Hoeffding estimate
gives at most 27 independent trials per setting for joint
risk 0.01 across three settings. Calibration has its own
0.01 budget in the report. The low trial count requires an
extremely large number of ideal checks per trial. These checks
restrict both the dynamics and the scope of the result. Long
unfiltered propagation, a proper clock and a rest energy remain
open.
