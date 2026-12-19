# A continuum instrument for the paired reports

**2a · What the receivers can check.** Homes 0 and 319
agree on the active reports of each [settled sphere](README.md#replay).
They can each predict a closing, the following opening average
and the loop at that opening, conditional on the comparisons
through the closing. Here one free quantum field in three
space dimensions with an external drive gives a joint distribution
for all those reports. A classical Gaussian process does too.
The construction supplies the geometry, the drive and the instrument.

[Plan](PLAN.md) · [Reader](records.py) · [Vacuum](vacuum.py) ·
[Scores](trial.json) · [Checks](test_diamond.py)

## Measurements and clock

Use the [regular ball calibration](../regular_ball/WAVE.md).
An active origin write advances its reference clock by
$\pi/(6\log 3)$ modular units. Align the origins by active
label. Supply $v=5.37960413$ unit-radius light times per write
and $h=1/3$. The alignment, choice of whole turns and
identification of a closing with the next opening are part
of the model. A receiver can make the comparisons after
delivery. Its receipt dates need not agree with the origin
labels.

Use the delivered layout, opening loads and opening differences
through each closing. Reconstruct each transaction, checking
both endpoints. The [drive](../regular_ball/drive.py)
uses the actual nonlinear update, including one evaluation
of the loop after the closing step. The last evaluation
needs no setting at the next opening. A second calculation
uses the other endpoint, prefix and suffix products and a
Taylor exponential. The largest disagreement over all reports
is below $8.2\times10^{-12}$. The seed, meter targets, later
comparisons and stop time supply no forecast. Restrict the
forecast to the first 24 paired cuts or the earlier end of
the pairs. Long replays can accumulate rounding error.

Take the three dipole and five quadrupole components of the
[angular instrument](../../unison_loom/relativity.py).
For one real component let $P$ be the closing mean and $G$
the next direct loop mean. Write $k$ for its mesh frequency,
$q$ for the first Robin root and $B=k\sqrt{vq/\sin(vq)}$.
With the supplied calibration set

$$
 Q=P/B,\qquad U=\frac{hB}{v}\left(\frac{hP}{2}-\frac Gk\right),
 \qquad L=\begin{pmatrix}
 B&0\\ B&0\\ hkB/2&-vk/(hB)
 \end{pmatrix}.
$$

Thus $L(Q,U)^T=(P,P,G)^T$. This uses the
[direct loop](../regular_ball/WORK.md). Unwrapping the
accumulated link angle gives another interior. The instrument
is calibrated for these eight components. Hand signs, higher
angular modes and individual edge readings outside these
projections have no continuum prediction here.

## One field over the entire run

Use the Minkowski massless scalar in 3+1 dimensions. At each
cut $u=av$ assign its mean and time derivative the expansions
of $Q$ and $U$ against $b(r)Y(\hat x)$, with real orthonormal
harmonics and $b=j_\ell(qr)/\sqrt{\int_0^1r^2j_\ell(qr)^2dr}$.
Use the [plane wave interpolation](../regular_ball/WAVE.md#from-a-cut-to-a-smooth-interior)
with these data, zero before the first blend. Only the
mean has the prescribed radial shape at the cuts. There is
no reflecting boundary for vacuum fluctuations.

More explicitly, let $\psi$ denote that smooth interpolation
of the means. Multiply by a smooth radial cutoff $\chi$ which
equals one through 1.05 and vanishes from 1.07 outwards.
A linear source $J=\Box(\chi\psi)$ then has support in that
annulus. The retarded solution is $\chi\psi$ by zero initial
data and uniqueness. The blend interval in plane wave phase
is $[4.22,4.30]$ after each opening. The earliest change is
at least $4.22-1.07>\pi$ later and $4.30+1.07<v$. This
allows distribution of the settings in the proposed chart
given rapid processing. The source produces a coherent
displacement of one vacuum. The field is free in each unit
causal diamond. The boundary energy supply and distribution
apparatus are external. The [measured work problem](../regular_ball/FLOOR.md)
still applies.

## A simultaneous reading

At a cut smear the field and its velocity with $f(r)Y$,
where $f=Cr^\ell(1-r^2)^2$ on the unit ball and zero outside,
$\int r^2fb\,dr=1$. Let $N=\int r^2 f^2dr$. Smooth compact
interior smearings approach this one in the field and
velocity norms. Their means are $Q,U$ and the measured
pair has commutator $i\lambda N$. We take
$\lambda=6h\kappa/v$, motivated by the
[central normalization](../../unison_loom/QUANTUM_SURFACE.md)
and the determinant $h/v$ of the map from $(G/k,P)$ to
$(Q,U)$. The action and this identification are supplied.
The factor $N$ belongs to the smearing.

At each cut and for each component add one independent
auxiliary canonical pair $(a,b_a)$ with commutator $i\lambda N$
and variance $\lambda N/2$ in each quadrature. Read
$(Q_f+a,U_f-b_a)$ together. The commutators cancel.
Between different cuts all points of the two supports
have timelike separation bounded away from the light cone
since $v>2$. In 3+1 flat dimensions the massless commutator
is supported on the cone, as follows by taking the difference
of the two boundary values of the vacuum kernel below.
The classical source leaves it unchanged. Distinct harmonics
are orthogonal. Thus these joint pointers commute across
the run even though their vacuum errors correlate. This
requires an ideal distributed measurement. Mass, curvature
or a reflecting wall could spoil that argument.

Apply $L$ and add independent electronic errors with
variances $(3,3,3\alpha)$ per component, with $\alpha$
the layout loop factor. Use all time correlations of the
quantum part. Per unit action the real field covariance is

$$
 \mathrm{Re}\frac{1}{4\pi^2(|x-y|^2-(u-u'-i0)^2)}.
$$

The angular integral for the lag $t=u-u'$ uses
$P_\ell(z)/(2\pi)$ times the reciprocal denominator without
$4\pi^2$, with $z$ the cosine and radial weights $r^2 f$.
For the resulting scalar covariance $C(t)$ the matrix has
rows $(C,-C')$ and $(C',-C'')$. At zero lag the variances
are $\int_0^\infty p^j\widehat f(p)^2 dp/\pi$ for $j=1,3$,
where the radial Bessel integral gives
$\widehat f(p)=8C j_{\ell+3}(p)/p^3$ with $C$ the smearing
constant. [The equal-argument Bessel integral](https://dlmf.nist.gov/10.22#E57)
gives the two diagonal entries. A separate frequency
integration checks lag zero and the next two lags to $10^{-7}$.

## How well can this be distinguished?

Use the ideal independent Gaussian meter law conditional on
the settings. The [test](trial.py) whitens each entire
history. Under a specified model the sum of squares has
one chi-square degree per scalar report. The joint 1%
threshold is $7.09\times10^{-6}$ per tail over 137 histories,
four panels and five models. These are exploratory comparisons
on reused archives.

| Panel | Reports | Field sum of squares | Native sum of squares | Field log likelihood minus native |
|---|---:|---:|---:|---:|
| Original | 16,008 | 16,180.99 | 16,190.89 | +0.029 |
| Clock | 6,912 | 6,794.03 | 6,798.25 | −0.014 |
| Validation | 26,976 | 27,016.05 | 27,032.57 | −0.033 |
| Receivers | 27,216 | 26,786.34 | 26,802.74 | −0.164 |

Including the separate selected booking, the 3,237 cuts give
77,688 reports. At $\kappa=0.000109$ all 137 histories
pass the residual check. The total field log likelihood
falls 0.190 nat below the native one. The total divergence
from field to native is 0.0141 nat. Zero signal fails on
118 histories and omitting the nonlinear correction fails
on 135. With the [primitive convention](../THERMAL.md)
$\kappa=1/6$ the predicted noise is too large on all 137.
These statements concern this calibration only.

**An exact ambiguity.** Whiten by the native errors. Call the
pointer covariance in these units $\kappa M$, including the
auxiliary pairs. A different electronics calibration
$I-\kappa M$ reproduces the native covariance exactly.
This deliberately introduces correlations. It uses no
readings and has consistent restrictions at every duration.
A causal Gaussian filter can generate it by successive
conditional sampling. It does not explain the native noise.

To verify positivity uniformly, put $D=\int|\nabla(fY)|^2$.
The equal-time operator norm per unit action is bounded by
$\max(2N/\pi,\sqrt{ND})/2$. The field bound follows by the
Schur test on $1/(2\pi^2|x-y|^2)$ whose integral on the
ball is largest at its centre. The velocity bound follows
by Cauchy–Schwarz in momentum space. For lag $jv$, $j>0$,
put $g_0=v^2-4$. Since $\|fY\|_1^2\le4\pi N/3$, the absolute
entries for value, mixed and rate are at most $N/(3\pi)$ times

$$
 \frac1{g_0j^2},\qquad \frac{2v}{g_0^2j^3},\qquad
 \frac{2/g_0^2+8v^2/g_0^3}{j^4}.
$$

Sum both directions and both mixed entries, add $N/2$ for
the auxiliary, then multiply by $6h/v$ times the squared
norm of the whitened $L$. This bounds $\|M\|$ by 27.71
and 87.03 respectively. More than 99% of the unit noise
budget remains in each band at the small action. The
primitive convention already gives a negative eigenvalue
of the proposed electronics covariance on the 24-cut test.
A classical Gaussian implementation of these commuting
readings remains indistinguishable. A different instrument
with independently calibrated noise and tests of incompatible
operations would be needed for quantum identification.
