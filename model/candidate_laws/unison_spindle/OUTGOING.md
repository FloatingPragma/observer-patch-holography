# Do the two electric reports see opposite horizons?

**2a · The proposed identification fails.** A closing and the
next opening are separate measurements with the same expected
value on Spindle. If one sees an incoming wave and the other sees
its outgoing continuation at the same label, the dipole should
follow a specific response. At the direct hand rate it disagrees
with the readings. There is also an obstruction to **exact** equality
at every positive rate for pulses of one sign per component per
write. Small positive rates still fit within instrumental errors.

[Incoming construction](HORIZON.md) · [Scattering test](outgoing.py) ·
[Results](outgoing.json) · [Checks](test_outgoing.py) ·
[Finite implication](Fringes.lean)

## Predict a second measurement

**1 · Preparation and 2b · shared records.** Use the same eight
settled spheres, angular modes, transfers, loop reports and clocks as
the incoming test. Either receiver can reproduce the comparison.
They did not independently measure a horizon crossing. Assign the
next opening the role of an outgoing value. Test equal incoming
and outgoing time origins and gains, antipodal angles and the
reflection sign that gives the regular flat solution. These
additional assumptions can fail.

In the [incoming integral](HORIZON.md) put $t=x+u$ and take
$x\to\infty$ at fixed retarded label $u$. With an integrable
source the outgoing prediction in this convention becomes

$$
Y_\ell(u)=(-1)^{\ell+1}\int_u^\infty
P_\ell(1-2e^{-K(v-u)})j_\ell(v)\,dv .
$$

In flat space the signed kernel is $-1$ for both bands. This
comparison is made retrospectively at the receiver. It uses
later impulses on the incoming horizon. It cannot predict an
outgoing observation at label $u$ from a journal ending at $u$.

For integer $u=1,\ldots,T-1$ keep all intervals ending by $T$.
At positive $K$ the unobserved future contributes only the span
of $1,e^{Ku},\ldots,e^{\ell Ku}$ because the kernel is polynomial
in $e^{Ku}$. At zero it contributes only a constant. Remove these
columns separately per run and mode with an orthonormal complement
$Q$. No future continuation is fitted as data. Integrate against
the smooth pulse from the incoming construction to give a matrix
$H$. The residual $Q^\top(O-HX)$ has covariance
$3\,\mathrm{Id}+\sigma^2 Q^\top HH^\top Q$. Here $O$ contains
the next openings and $X$ the measured impulses. Test a uniform
pulse and the closing reports separately.

| Rate per central write | Count | Squared residual after whitening | Upper tail | Dipole upper tail |
|---|---:|---:|---:|---:|
| 2.99457 | 3,128 | 3,682.24 | $1.57\,10^{-11}$ | $2.23\,10^{-17}$ |
| 0.0001 | 3,128 | 3,170.08 | 0.295 | 0.392 |
| 0 | 3,232 | 3,262.86 | 0.348 | 0.435 |

At the hand rate the uniform pulse gives $5.59\,10^{-11}$ and
the closing meter gives $3.35\,10^{-8}$ overall. The quadrupole
alone is inconclusive. At zero the prediction reduces to the
incoming memory up to an arbitrary constant. Its agreement is
expected for this detector. The different nuisance dimensions
also prevent ranking curvatures by these tails.

## What if every pulse changes shape?

For one dipole component write $P_i$ for its expected incoming
electric value. Let $I_i=P_i-P_{i-1}$ and

$$
R_i=\int_i^\infty j(v)\,dv,\qquad
E_i=\int_i^\infty e^{-K(v-i)}j(v)\,dv .
$$

Exact equality to the outgoing prediction requires $P_i=R_i-2E_i$.
Since $R_i+P_i$ is constant, $E_i=c-P_i$ for a single constant
$c$. A constant offset in the equality would only change $c$.
For $K>0$ set $q=e^{-K}<1$. Suppose $j$ keeps a single sign
in this component during each write. Its exponentially weighted
integral on that write equals $m_i I_i$ with $q\le m_i\le1$,
including the zero case. Then

$$
c-P_{i-1}=m_i(P_i-P_{i-1})+q(c-P_i),
\quad (1-q)c=(1-m_i)P_{i-1}+(m_i-q)P_i .
$$

Thus **every consecutive pair brackets the same value**.
[Lean checks the midpoint inequality](Fringes.lean) under these
premises. It allows different moments at every write. It does
not turn an approximate equality into an exact one.

The first test selected disjoint high and low pairs by cumulative
measured impulses. For each dipole component group paired labels
from the start, drop an unmatched end and use the top and bottom
quarters rounded down. Subtract the higher endpoint of the low
pair from the lower endpoint of the high pair, using averaged
electric meters. Under the hypothesis at least one fixed choice
of endpoints has nonpositive mean difference. The observed
minimum is bounded above by that contrast. Across 147 comparisons
this gave only 0.532 standard errors. The test is inconclusive.

**A second, exploratory test** uses the more precise measured
impulse to bound how wide a bracket can be. For intervals
$i=2,\ldots,T-1$ weight the midpoint of consecutive closings
by the corresponding midpoint of next openings, centred within
each run and component. Write the resulting weights as $w_i$.
Conditional on those independent openings, form

$$
Z=\sum_i w_i(C_{i-1}+C_i)/2-\tfrac12\sum_i |w_i X_i| .
$$

Under the hypothesis the absolute departure of the true midpoint
from $c$ is at most $|I_i|/2$. Since $\sum w_i=0$, replacing
$|X_i|$ by $\operatorname{sign}(I_i)X_i$ with a fixed choice of
sign at zero gives a Gaussian upper bound for $Z$ with mean at
most zero. Its variance, with missing endpoint weights set to zero,
is $3\sum_i[(w_i+w_{i+1})/2]^2+\sigma^2\sum_i w_i^2/4$.
This accounts for reuse of adjacent closings. Sum over columns
and runs.

| Histories | Weighted intervals | Standard errors | Swapped meters |
|---|---:|---:|---:|
| L1 | 150 | 0.42 | 0.66 |
| L2 | 1,062 | 6.58 | 7.44 |
| All | 1,212 | 6.46 | 7.31 |

The combined upper tail is $5.38\,10^{-11}$ for the original
assignment. Swapping reuses the records. This calculation followed
the inconclusive comparison on the same data.

**Why slow expansion can still fit.** An error in the equality
is amplified by division by $1-e^{-K}$ in the bracket argument.
The exact restriction therefore provides no uniform exclusion
at finite tolerance as $K$ tends to zero. An incoming field alone,
different time labels, a genuinely separate outgoing detector,
additional sources, or pulses changing sign inside a write lie
outside this exclusion.
