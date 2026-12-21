# Can the same gain explain two exposures?

Take the [two projected changes and mean forces](DESIGN.md) at
one station. Test their relative response even if the absolute
sensitivity changes between preparations. These are measurements
of the electric records shared by Unison Spindle and Unison Loom.
The final law has not been found.

## 2a · Observer measurements

Let $X_i,Y_i$ be the projected impulse and mean force in interval
$i$, with error variances $6,w_i$. Use the longer interval first
when the lengths differ. Set $r_1=r$ and $r_2=1$. At a proposed
relative exposure $r$ test

$$
 \mathbb{E}X_i=g r_i\mathbb{E}Y_i .
$$

Each pair of intervals has its own arbitrary real $g$ and two
arbitrary underlying forces. The same $r$ must work throughout
the selection. All means and variances condition on the
measurement settings and selection instrument.

### Why use a signed area?

Form two columns with entries $x_i=X_i/\sqrt6$ and
$y_i=r_iY_i/\sqrt6$. Under the hypothesis their means are
parallel. Put $u_i=r_i^2 w_i/6$ and $U=\max(u_1,u_2)$.
For the proof, augment each $y_i$ with independent centred
Gaussian noise of variance $U-u_i$ and divide the augmented
column by $\sqrt U$.

Each column has isotropic unit Gaussian errors and the two
columns are independent. Reflect both in their common mean
direction. If both means vanish, use any direction. This
preserves the joint distribution and reverses the determinant
of the two columns. Thus every bounded odd function of that
determinant has mean zero. The [Lean identities](ExposureReflection.lean)
check reflection, preservation of inner products and the change
of sign. The normality and independence assumptions enter the
probability argument separately.

### No artificial readings

Integrate out the added errors. Given the actual readings, the
determinant has conditional mean and variance

$$
 D=(x_1 y_2-x_2 y_1)/\sqrt U,\qquad
 V=x_1^2(1-u_2/U)+x_2^2(1-u_1/U).
$$

For standard normal distribution function $\Phi$, the odd
function $2\Phi(d/s)-1$ of the determinant $d$ averages to

$$
 Z_s=2\Phi(D/\sqrt{s^2+V})-1 .
$$

This follows by comparing $d$ with an independent normal of
standard deviation $s$. Thus the [test](ratio.py) can use only
the measured columns. Under the null each $Z_s$ has mean zero
and magnitude at most one.

Use $s$ in $0.25,1,3$ and both signs of $\lambda$ with magnitudes
$1/16,1/8,1/4,1/2,3/4$. For each choice multiply
$1+\lambda Z_s$ over the independent station pairs. Each product
has expectation one. The average of the 30 products is an
e-value, a nonnegative test statistic with null expectation at
most one. Markov's inequality gives a risk of at most 0.0001 at
a cutoff of 10000. Use the same rule for each specified ratio
and retain all ties.

### What the cover includes

For interval lengths $n_1,n_2$ the same projection is used twice,
so the ratio of the two force noise scales after multiplication
is $t=r\sqrt{n_2/n_1}$. Express both force readings in their own
noise units. Their coefficients in $D$ are proportional to
$\min(1,t)$ and $\min(1,1/t)$. On either side of unity one
coefficient is one. In the other coefficient the numerator is
linear and the added variance decreases. Use the two endpoints
to enclose both quantities, then enclose each signed factor and
each product. Keep ambiguous intervals down to width $1/4096$
in the varying coefficient. Map both sides back to $r$. Include
zero and the limiting tail. The reader reports the union of the
surviving intervals with an open upper end for an unbounded
tail. The numerical calculations use double precision with a
guard of $10^{-8}$ in log evidence.

One inversion covers a specified true ratio with the stated
risk. It does not give a simultaneous positive test of every
surviving ratio. Empty sets reject the common ratio model.
A fixed late to early sensitivity must agree with the first
placement and with the reciprocal of the other placement.

## 2b · Shared geometry

The balances can discriminate between responses to different
numbers of reports. The ratio here uses known lengths in the
calibrated variance. The [other test](CLOCK.md) withholds even
that information. Either test requires a stable relative
calibration inside each pair of measurements.
