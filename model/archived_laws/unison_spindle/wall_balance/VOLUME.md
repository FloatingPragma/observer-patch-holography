# Which volume changes can these records predict?

**2b · Proper volume close to the wall.** The first prediction
concerns two thin layers on opposite sides of a wall with fixed
angular area. A layer has a calibrated proper thickness $\delta$
at a common wall time $u$. It differs both from a station's
[local ball at fixed volume](READINGS.md) and from the set of
origins whose reports that station has received.

Use the [local construction](COLLAR.md) with the outward sign
fixed. On a slice of constant $u$ the spatial area density at
normal depth $z$ equals $\sqrt{\det\sigma}(1+2zC+O(z^2))$.
Let angle brackets denote the sphere mean. At zero coupling
$A=B=0$, $C=1$, $w=-\beta f$. The mixed stress at the wall is
$U_{zu}=-\beta f f_u/3$. Integrate the momentum constraint over
the closed sphere. The angular divergence drops out, giving

$$
\partial_u\langle C\rangle=\frac{g\beta}{12}
\partial_u\langle f^2\rangle+O(g^2).
$$

The [finite algebra](Balance.lean) uses vanishing integral of
the divergence as input. The flat solution has time-independent
volume. Subtracting the opening ($f=0$ by calibration) gives

$$
\frac{\Delta V_\pm}{4\pi}=\pm\delta^2 g
\frac{\beta}{12}\langle f^2\rangle
+O(\delta^2 g^2+\delta^3g)
$$

for the outward and inward layers respectively. Thus the
leading change is determined by **values at samples** regardless
of the shape between them. This statement requires the two
angular bands alone, a common slice, the Robin rule and
the positive coupling branch. Both thickness and coupling
remain uncalibrated.

| [Mean over paired samples](stations.json) | Interval for $\beta\langle f^2\rangle/12$ |
|---|---:|
| Neutral | [0.002280, 0.003009] |
| Unconditioned | [0.002499, 0.003555] |
| Fresh | [0.002693, 0.003478] |

The intervals use the simultaneous [meter bounds](READINGS.md)
and are rounded. Relative to the blank opening, on average the
outer layer grows and the inner layer shrinks to this order.
They give no sign for a whole interior or a distance to another
observer. At one point even the local rate can change sign.
For instance choose initial mixed data
$B=\pm\epsilon^3\nabla_\sigma(x\cdot n_i)$ on a chosen cut,
$g=\epsilon^4$, $C=1$. At station $i$ the vector vanishes but
its divergence is $\mp2\epsilon^3$. This term dominates the
order $g$ flux in $2C_u$ and flips the rate with unchanged
meter predictions. The analytic construction allows these
data by subtracting the initial analytic one-form from $b$.

## 2a · Do the measured powers keep rising?

Use the same 4,246 paired labels, excluding the blank opening.
The [window comparisons](history.json) give no separation of
first and last thirds on any history. No disjoint complete
blocks of equal dyadic width separate in the search over
8,388 blocks. The [calculation](history.py) budgets 1% family
error separately for each comparison design. Inconclusive
intervals leave changes possible.

A [follow-up](order.py) tests a stronger hypothesis. If all
samples are nondecreasing, an equal number of early samples
cannot have greater total power than late ones. Interchange
early and late to test nonincrease. Split into equal halves,
dropping an unmatched middle label. Choose the highest fifth
of one half and the lowest fifth of the other using a selector
independent of the errors of the test readings. Use at least
one per half. For one selector use closings and test with next
openings. For another use the conditional forecast based on
the public initial contrast and transactions and test with the
mean of both electric meters.

Write $y,z$ for the high and low test vectors, $\mu,\nu$ for
their means, $\sigma^2$ for the error variance (3 or 1.5) and
$c_j$ for the [power gains](READINGS.md) repeated over the
selected labels. For selector high values $m$ put $h_j=c_jm_j$,
$M=h\cdot m$. Test $\sum c_j\mu_j^2\le\sum c_j\nu_j^2$.
For $0<w<1/(2\sigma^2\max c_j)$ define

$$
s_j=1-2\sigma^2 w c_j,\quad \tau_j=w c_j/s_j,\quad
D=\sigma^2\|h\|^2+M/(2w),\qquad \lambda=M/D.
$$

For the observed score

$$
L=\lambda h\cdot y-\sum_j\tau_j z_j^2
-\tfrac12\left(\lambda^2 D+\sum_j\log s_j\right)
$$

the null implies $\mathbb E[\exp L]\le1$. Indeed each low
factor has expectation $\sqrt{s_j}\exp(-wc_j\nu_j^2)$ and
the high linear factor has Gaussian log moment
$\lambda h\cdot\mu+\lambda^2\sigma^2\|h\|^2/2$.
Use $\lambda h\cdot\mu\le w\sum c_j\mu_j^2+\lambda^2 M/(4w)$.
Select $w$ on a grid of 1% through 99% of its upper limit by
maximizing the expected score under the selector values, with
no test readings used. Independent runs allow adding log scores
for the joint null.

## Results and limits

The [first analysis](order.json) uses threshold
$\log(23\cdot2\cdot2/0.01)=9.127$. The closing selector is
inconclusive. With conditional forecasts, two individual
histories resolve **both** an increase and a decrease.

| History | Increase score | Decrease score |
|---|---:|---:|
| L2-730100 | 20.14 | 15.18 |
| L2-741171 | 29.84 | 40.62 |

For an additional [selector without field replay](meter.py)
estimate the closing sequence by weighted least squares using
the closings and the recorded increments $J-dkG$ from the
transactions and loop meter $G$. Start with zero opening mean.
Use the same independent following openings for the test.
Include the separate twelve [clock histories](../causal_clock/README.md).
Matched Loom controls share the electric reports and count once.
The [threshold](meter.json) is $\log(36\cdot2/0.01)=8.882$.
No individual history passes in either direction.

| Joint null across a panel | Increase score | Decrease score |
|---|---:|---:|
| Neutral | 10.48 | 12.88 |
| Unconditioned | 10.50 | 11.02 |
| Fresh | 19.42 | 4.25 |
| Clock | 22.35 | −0.26 |

Rejection in a pool places a change somewhere in that panel.
Two pooled rejections can concern different histories. These
are exploratory follow-ups on known records, with separate
error budgets, no allowance for choosing the interpretation,
and no inference of an expansion history of our universe.
