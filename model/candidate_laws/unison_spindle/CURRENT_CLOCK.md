# Can the incoming sky and the travelling clock use one calibration?

**On L2-6093 the two sealed deliveries and one angular channel
already test a proposed identification.** Let the incoming electric
increments contain the free impulse of the clock's angular oscillator
with unit coefficient. Give its thermal reference and the incoming
current the same de Sitter rate per write. Under the comoving
placement below even an entangled auxiliary field requires a ratio
of current normalization to oscillator action above 2.12. Assigning
the same action in the proposed bulk convention gives 0.00633.
Shrinking both actions together cannot fix the discrepancy.
Allowing the contribution to [vary on every write](#could-attenuation-rescue-the-same-source)
also limits how much measured current it can carry.

The joint assignment fails. The [incoming reconstruction](HORIZON.md)
on its own never requires this assignment. In particular a displaced
classical signal still permits the same reconstruction and the
[conditional beam prediction](FOCUSING.md). The deliveries leave
the physical clock and the identity and rest energy of the carrier open.

[Reader](current_clock.py) · [Matrix checks](test_current_clock.py)
· [Finite algebra](CurrentClock.lean) · [Instrument noise](IMPULSE_NOISE.md)

## 1 and 2a · What the receivers use

Use the eight unchanged [Spindle settlements](manifest.json), LF
SHA-256
`ef85f323a14f79bf09aba688bdedbb84afb9e25c174f05976971be1a47210767`.
On L1 observers 0 and 79 compare the packets. On L2 they are 0
and 319. Count each origin once. The receiver combines each
closing with the next opening where available and compares their
increments with the signed transfer minus the measured loop force.
Use the full contrast and the ideal continuous meter calibration of
[the current test](NULL_CURRENT.md). Inferred electric increments
before meter error are the quantities to be identified. Hold fixed
the displacement and settings. This calculation introduces no new
measurements.

On L2-6093 the two receivers commit their respective last active
packets at their own write 165. Each records receipt of the other's
at 178. In the [comoving test](INBOXES.md) assume fresh commitments,
causal delivery, the round centre positions, one proper period per
write including delivery and arbitrary offsets. The dimensionless
expansion rate satisfies $0\le K<0.000116$. Use this same period
and rate for one receiver's horizon samples **only in the joint
test**. The sealed records alone do not place a home in space.

## 2b · A necessary comparison of the two field descriptions

Take one real harmonic of frequency $k$ from the
[measured frame](../unison_loom/surface.py). Remove the prescribed
displacement. In the [angular oscillator](THERMAL.md) write
$h=1/3$, $[X,P]=6i\epsilon$ with $\epsilon>0$. The free increment
$R_t=P_{t+1}-P_t=-hk^2X_t$ precedes extra pointer disturbances.
The step $X_{t+1}=X_t+hP_{t+1}$ gives the recurrence with
$2\cos\theta=2-h^2k^2$ and $0<\theta<\pi$.
Hence $[X_t,X_{t+1}]=6ih\epsilon$ and

$$
[R_t,R_s]=i\epsilon(BJB^\top)_{ts},\quad
B_t=\sqrt{\frac{2k^4}{9\sin\theta}}\,
(\cos t\theta,\sin t\theta),\qquad
J=\begin{pmatrix}0&1\\-1&0\end{pmatrix}.
$$

Work over $n$ active labels with $t=0,\ldots,n-1$.
Equivalently $R=B r$ for one canonical pair $[r_1,r_2]=i\epsilon$.
The [incoming apertures](NULL_CURRENT.md) commute. Their fluctuations
$Z$ have covariance $\lambda C_K$ for the unit Toeplitz matrix in
that test. Already two consecutive apertures cannot equal $R$
as operators. This distinction disappears in a comparison of means.

Allow $Z=R+A$ with all auxiliary operators commuting with $r$.
Their mutual commutator must cancel that of $R$. The auxiliary
can describe a second mode or additional noise. This restriction
keeps the first oscillator's coupling fixed. It excludes
feedback that changes the oscillator response, arbitrary attenuation,
and assigning only the measured mean to a horizon. Neither clock
signs nor unmeasured operators enter the receiver's noise statistic.

### Independent preparation gives a sharp threshold

If $A$ and $R$ have zero cross covariance, positivity of the
oscillator uncertainty matrix and of the complex conjugate auxiliary
uncertainty matrix gives

$$
\lambda C_K+i\epsilon BJB^\top\succeq 0,\qquad
\frac{\lambda}{\epsilon}\ \ge\
d_K=\sqrt{\det(B^\top C_K^{-1}B)}.
$$

Indeed whitening leaves a skew matrix on a plane with singular
value equal to the area spanned by the two whitened columns.
For sufficiency let $LL^\top=C_K$, and let $\Pi$ project onto
the columns of $L^{-1}B$. Give $R$ covariance
$\lambda L\Pi L^\top/2$ and $A$ the remainder. On the whitened
plane these are two independent isotropic Gaussian pairs with
opposite commutators and variance at least $\epsilon d_K/2$ per
coordinate. Use independent commuting Gaussian noise in the
complement. The oscillator covariance lies in the range of $B$,
so this uses only one initial pair for $R$. This proves sufficiency
for the finite Gaussian aperture law with a freely prepared oscillator.
The additional thermal marginal below can restrict it further.

At a fixed $k$ the unwhitened area is

$$
d_{\rm I}=\frac{k^4}{9\sin\theta}
\sqrt{n^2-\frac{\sin^2(n\theta)}{\sin^2\theta}} .
$$

This follows by summing $\exp(2it\theta)$. At fixed finite rate
the current covariance has bounded norm as $n$ grows, as shown
below. No fixed finite ratio can sustain this independent undamped
assignment for arbitrarily long observation windows. This limit
concerns a family of windows. The recorded windows are finite.

### Allow correlations, including entanglement

Give the oscillator the [quiet thermal marginal](THERMAL.md)
with modular increment $K/(2\pi)$ and principal frequency.
Then $\operatorname{Cov}(r)=\epsilon\nu I/2$ where
$\nu=\coth(\pi\theta/K)$, with $\nu=1$ at zero rate.
For any vector $v$, the largest commutator magnitude between
$v^\top Z$ and a unit direction of $r$ is
$\epsilon\|B^\top v\|$. Applying the two-observable variance
inequality to that pair gives a necessary ratio

$$
\lambda/\epsilon \ge b_K/(2\nu),\qquad
b_K=\lambda_{\max}(B^\top C_K^{-1} B)\ge d_K .
$$

A constructive sufficient ratio is
$b_K\tanh(\pi\theta/(2K))$, taking the factor as one at zero.
Choose the second pair with opposite commutator, the same marginal
and cross covariance $-\epsilon\sqrt{\nu^2-1}\,I/2$. This Gaussian
pair obeys the uncertainty relation, as can also be seen by
taking the sum and difference as scaled vacuum quadratures.
The sum commutes and contributes
$\epsilon(\nu-\sqrt{\nu^2-1}) BB^\top$ after projection.
Add the remaining positive covariance with a classical Gaussian.
The two bounds need not coincide.

| L2-6093 quadrupole, 165 active labels | Necessary ratio | Constructive ratio |
|---|---:|---:|
| Flat | 4.25428 | 8.50857 |
| Ordinary hand, $K=2.99457$ | 1.04298 | 1.06774 |
| Fast control, $K=200$ | 0.00065267 | 0.00065267 |

The last entries coincide only to displayed precision. At 200
the bulk ratio fits this one covariance with correlations. That
rate fails the comoving delivery test. This control shows why
the clock and placement assumptions matter.

### An upper bound for every allowed comoving rate

Write $D=C_K(0)$ and use the [aperture autocorrelation](NULL_CURRENT.md)
$B_{\rm ap}$. The diagonal obeys
$49/8\le D\le49/8+0.7K$. Indeed $0\le B_{\rm ap}\le0.7$
by Cauchy–Schwarz. The positive kernel difference integrates
to $K/2$ over the positive half-line by evaluating
$-1/s+(K/2)\coth(Ks/2)$ at both ends.

The absolute off-diagonal row sum is at most $117/40$.
Replace each positive kernel by $1/s^2$. The autocorrelation
integrals on $[0,1]$ with weights $1$ and $(1-s)^{-2}$
are $0.245$ and $0.4825$ by polynomial integration. Thus
the first neighbour on each side costs at most their sum.
For $d\ge2$ use $d^{-2}+(d-1)^{-2}$ times $0.245$, summing
the two series to at most three by integral comparison.
This proves the stated bound uniformly in window length.

On L2-6093 the measured quadrupole has $k=0.884981\ldots$
and $d_{\rm I}=38.5345\ldots$. Thus
$d_K\ge d_{\rm I}/(9.05+0.7K)$. Use
$\nu\le1+K/(\pi\theta)$ and the sealed upper limit on $K$.
An independent auxiliary needs a ratio above 4.25. Even
the correlated thermal alternative needs a ratio above 2.12.
The bulk ratio $1/(16\pi^2)$ assumes the bulk action equals
$\epsilon$. The radial ratio $1/(4\pi)$ and equal numerical
units also fail. An independently changed normalization,
a different mapping of homes or a dissipative response requires
its own test. No exclusion applies to all horizon readings.

## How much absolute noise do all eight histories allow?

For this separate test assume the same $\epsilon,\lambda,K$ on
every measured harmonic and history, independent preparations
and independent auxiliary noise. The first two rows use the
[full electric comparison](NULL_CURRENT.md). The third works
for any fixed nonnegative rate. All rows reuse the same data.

| Clock | Minimum factor | Noise upper limit | Upper limit on $\epsilon$ | Minimum integer power for unit gain |
|---|---:|---:|---:|---:|
| Flat | 8.33335 | 0.010977 | 0.001318 | 127 |
| Ordinary hand | 6.95324 | 0.009439 | 0.001358 | 123 |
| Any rate, white floor | 14.26699 | 0.056013 | 0.003927 | 43 |

For a fixed clock the factor is the largest $d_K$ and the
noise parameter is $\lambda$. For the last row each block has
$C_K\succeq(D-117/40)I$. Since
$\lambda(D+117/40)\ge\epsilon\max d_{\rm I}$, all blocks have
noise at least $\epsilon(64/181)\max d_{\rm I}$ times identity.
The last noise parameter is this white variance floor.

For each row, whiten the 3,360 components with the calibrated
meter covariance plus the candidate fluctuation covariance.
Invert the lower 0.025 chi-square tail as in the current test.
A larger Gaussian covariance increases every ordered eigenvalue
after whitening, so the floor is conservative. Use the unrounded
limits for the optional [unit gain conversion](RECIPROCAL.md)
$6q\epsilon=1$. The rows are separate exploratory tests.
No powers are measured. No additional pointer or hand disturbance
has been added to the horizon noise. The competing
[reciprocal detector test](IMPULSE_NOISE.md) has different premises.

## Could attenuation rescue the same source?

**This test uses the observed transfer strength.** Allow a different
real coefficient $a_t$ for each write, harmonic and history.
Use $Z=\operatorname{diag}(a)B r+A$. Keep the correlated thermal
marginal, the ratio $r_*=\lambda/\epsilon$ and a common upper
rate $K_*=0.000116$ from the proposed comoving assignment.
The coefficients may depend on all settings, including the
transactions. They must be fixed before using the analogue
outcomes. For this test alone assume $0<\epsilon\le1/6$ in each
block, independent preparations and independent Gaussian current
channels as in the incoming model.

Assume that the same coefficient attenuates the immediate response
to a transfer. In a block with measured current $J_t$, prescribe
the mean increment $b_t J_t$ minus the full loop force, with
$|b_t|\le |a_t|$. This allows a transfer response up to one before
attenuation. It permits a separately supplied loop displacement
but rules out a separate bypass of the current through the drive.
Keep the independent calibrated meter errors. In particular this
uses the noise of the incoming apertures with fixed loop means.
The reciprocal probe kicks are a separate model.

Apply the correlated variance bound to the two columns after
multiplication by $a_t$. The largest eigenvalue of their Gram
matrix is at least half the trace. Every original row has
squared length $\beta=2k^4/(9\sin\theta)$. Hence

$$
\sum_t a_t^2\le
\frac{4r_*(1+K_*/(\pi\theta))(9.05+0.7K_*)}{\beta}.
$$

Use the [transfer reading](RECIPROCAL.md) within each write,
$s^2=6+\alpha k^2/3$, $w_t=J_t/s^2$ and $I=\sum_t w_tJ_t$,
summing all channels and histories. The receivers get
$\widehat b=\sum_t w_t(C_t-O_t+hkG_t)/I=1.152107$.
For each block maximize $\sum_t w_tJ_t|a_t|$ subject to
the radius above. The unconstrained maximizer follows the
nonnegative weights. With $|a_t|\le1$, saturate entries above
one in descending order and repeat using the remaining radius.
This solves the multiplier equations. The checks independently
minimize the dual bound over the price of squared length.

Sum these maxima and divide by $I$ for a conservative mean ceiling.
The variance is at most
$[I+r_*(9.05+0.7K_*)\sum_t w_t^2/6]/I^2$.
Use a one-sided Gaussian upper tail when the measured response
exceeds the ceiling.

| Convention | Capped mean ceiling | Tail bound | Uncapped ceiling | Tail bound |
|---|---:|---:|---:|---:|
| Bulk | 0.229 | $8.7\,10^{-8}$ | 0.231 | $9.3\,10^{-8}$ |
| Radial | 0.650 | 0.00241 | 0.817 | 0.0301 |

Bounds are rounded up. These are exploratory comparisons on
the same histories. The bulk assignment remains in tension
even allowing amplification in selected writes. A response
from another source, correlations between preparations,
a different clock or an independent amplitude calibration
would change this test. No detected signal is identified
as a particle.

## Reproduce

~~~sh
python -B -m model.candidate_laws.unison_spindle.current_clock
python -B -m pytest -q model/candidate_laws/unison_spindle/test_current_clock.py
~~~

The checks propagate the original two-coordinate matrix, test
uncertainty at and below the sharp bound, construct the correlated
control and invert the white floor in cumulative coordinates.
The numerical comparisons use floating point. The Lean file covers
finite algebra and rounded arithmetic only.
