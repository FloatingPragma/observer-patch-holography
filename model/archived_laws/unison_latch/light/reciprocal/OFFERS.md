# Do the two offers resolve motion during a tick?

**A difference between two ends of one contact has no demonstrated
time ordering.** On L1 Latch 202612919, receiver 8 has both ends'
offers. They give a useful test of the proposed field description.
If the half-difference directly read the first time moment of the
field, the [minimum focusing solution](BEAM.md) would predict a
bias that the repair law forbids. At the example gain even the
minimum simultaneous quantum noise is too large for the two
proposed readings.

[Archive](SKY_FLUX.md) · [General exposure](APERTURE.md) ·
[Reproduction and controls](test_aperture.py)

## 2a · One observer and a sign check

Use the same active writes and delivered reports as the six
opening averages. At each seam let $l,h$ be the lower and higher
addresses' offers. The [law](../../RULE.md) gives them the same
conditional mean and independent fresh errors of variance six.
Thus $(l-h)/2$ has **zero** mean, variance three, and is independent
of $(l+h)/2$ conditional on the past. Its sign decides an odd
split. The addresses have no built-in earlier or later meaning.

Project the differences with the same six orthonormal columns as
the averages. Call the results $Z_j$ and retain the earlier
forecast $m_j$ for the averages. The differences are available to
8 in its received records. For the quartic aperture define

$$
 M=\int k(s)f(s)\,ds,\qquad O=\int (s/L)k(s)f(s)\,ds .
$$

If each reported end were an exposure with response
$(1\pm s/L)k(s)$, the difference in field units would have
conditional mean $O$. Assume the same gain and sign map as for
$M$. The constant continuation gives $O=0$. The quadratic
continuation has $f(s)=7(1-s/L)^2M/8$, hence $O=-M/4$
since the quartic has second moment $L^2/7$.
It would give $\mathbb E[Z_j\mid\mathrm{past}]=-m_j/4$.
Swapping both end labels reverses the sign. Neither sign is
possible under the actual conditional law when $m_j\ne0$.

On 919 there are 37 active writes. On the delivered tape

$$
 \sum |m_j|^2=384.40435,\qquad
 \sum m_j\cdot Z_j=20.91709,\qquad
 \sum |Z_j|^2/3=186.62945
$$

in 222 scalar readings. The log likelihood ratios for conditional
mean zero against $-m_j/4$ and $+m_j/4$ at common variance three
are 5.7473 and 2.2611. Each is the sum of
$(|h_j|^2/2-h_j\cdot Z_j)/3$ for alternative forecast $h_j$.
These retrospective scores illustrate sensitivity. The exact
zero mean follows from the fair Gaussian comparison, independent
of these scores. The data alone give no calibration of $O$.

## Which area would follow from a measured first moment?

The [cone formula](APERTURE.md) gives the two response columns
$b=20w/L^4$ and $b_o=b(2-3r/L)$. With $x=r/L$ the measure
$b^2\,dr/A$, normalized to one, has density $42x^5(1-x)$.
The mean and variance of $2-3x$ are $-1/4$ and $3/16$.
Project the dipole onto the two orthogonal functions
$b/A$ and $(b_o+b/4)/A$ in the norm weighted by $A$. This gives

$$
 \frac{D}{gC}\ \ge\ \frac{21}{20}|M|^2+
                   \frac{28}{5}|O+M/4|^2 .
$$

With $O=0$ the factor on $|M|^2$ rises to **7/5**. Equality
is attained by $H=(42/5)x^2(1-x)M$, using the same recovery
$f(L-2r)=H+rH_r/3$. The constant field has the same two
readings and a larger factor $5/3$. On 919 the summed conditional
floor, in units $gCa^2$ and using the calibrated forecasts,
would rise from 269.08 to 358.78. This stronger prediction
requires an independently justified time moment. On the
present evidence the earlier conditional bound stands.

## Can a quantum detector read both directly?

Assume the [Maxwell vacuum reference](VACUUM.md) and an
independent apparatus adding zero-mean noise to each field
operator. For one electric or magnetic component denote the
two smeared operators by $F_0,F_1$. If the Fourier transform of
$k$ is $F(p)=15j_2(pL)/(pL)^2$, the odd transform is
$-iF'(p)/L=15i j_3(pL)/(pL)^2$. Their vacuum variances are
$V_0=25\hbar/(8\pi^2 L^4)$ and $V_0/2$ by the same Bessel
recurrence. The symmetrized cross covariance vanishes.
Their commutator is a scalar with magnitude $2B$, where

$$
 B=\frac{\hbar}{4\pi^2 L}\int_0^\infty p^2 F(p)^2\,dp
 =\frac{\hbar}{4\pi L}\int k'(s)^2\,ds
 =\frac{15\hbar}{28\pi L^4}.
$$

Indeed the imaginary cross term integrates $-p^3 F F'/L$
with factor $\hbar/(6\pi^2)$, giving the first expression
after integration by parts. The commutator is scalar because
the free field is linear in the canonical variables.

For commuting reports, the two apparatus noises must have the
opposite commutator. Equal total variance $v=2a^2$ and zero
cross covariance therefore require

$$
 (v-V_0)(v-V_0/2)\ge B^2,\qquad
 v\ge\frac34 V_0+\sqrt{(V_0/4)^2+B^2}.
$$

This follows from the variance uncertainty relation on the
apparatus. The one-window threshold is attainable. Take an
independent canonical oscillator, scale its conjugate quadratures
so their commutator cancels that of the field and their Gaussian
variances saturate the product, then add independent classical
noise for larger $v$. This is a supplied instrument.

For $\hbar=1$, $L=1/4$ the required total variance in field units
is at least 108.92. The example gain for the six averages gives
84.57. Raising it would also increase the inferred modular
energy. These are restrictions on this simultaneous linear
readout. The two classical offers themselves are perfectly
consistent. An operational test could instead use one timing
weight per preparation on separately matched repeats. It would
still need a derivation of that weight from the actual contact.
