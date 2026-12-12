# Can a single clock replace the second clock?

**Yes, on the calibrated annulus.** The inner observer times one
radial return and five returns at distinct oblique launch angles.
The outer observer reports the arrival angle of one of those rays.
Together with the charging action, these finite readings determine
at most one static spherical vacuum geometry, including its mass
and signed Λ in the inner clock's units. The [time-only corollary](#can-the-charge-comparison-be-withheld)
allows the observers to withhold the charging action. Three oblique launches
suffice if the actual interval contains no interior maximum of the
optical potential. No derivative of measured times is required.

## What the observers must supply

Use the [same uncharged spherical annulus](README.md#what-to-measure),
with stationary electrodes at areal radii $0<a<b$, common stress
reference and $F(r)=1-2M/r-\Lambda r^2/3>0$ throughout. The sign
of $M$ is unrestricted. Use light units. Supply the following
calibrations on this annulus.

* On the inner electrode, time each round trip on a single stationary
  proper clock. Take half its duration after removing known delays in
  that clock's units. Write $T_a$ for the radial reading and $T_X$ for
  a launch at local angle $\alpha$ to the outward radial direction,
  with $X=\sin^2\alpha$ strictly between zero and one. Use a prompt
  relay that reverses the local spatial direction at the outer plate
  and retraces the path. Require direct null propagation, no turning
  or grazing, calibrated angular settings and enough coverage for
  every return. Set $L_X=T_X/T_a$.
* Identify one of the outgoing rays at the outer electrode. Read its
  angle $\beta$ to the outward radial direction before reversal.
  Report $D=\sin^2\beta/X$. No outer elapsed time enters the test.
* Measure $P=W_aT_a/\gamma$ with reversible radial charging work $W_a$
  referred to the inner clock and $\gamma=Q^2/(8\pi)$ in the units of
  the [work comparison](../README.md). Require a common background
  subtraction, test fields and supports with negligible backreaction,
  and the same stationary geometry on every preparation.

This is a uniqueness result for exact readings. Existence requires
one admissible geometry reproducing every input. A measured interval
of uncertainty requires a corresponding bound on the set of allowed
geometries. Another launch angle tests a prediction left out of the
inference. The [charged return](../echo/README.md) and its
[phase calibration](../echo/reference/README.md) supply neither the
angular survey nor the physical identifications above.

## The quantity timed by the inner clock

Write $f=F(a)$, $d=1-a/b$, $\mu=2M/a$, $k=\Lambda a^2/3$ and
$h=d^2/f$. Here $h$ is a dimensionless geometric scale, separate
from the declared face step. Put

$$
 y=h(1-a/r)/d,\qquad u_r=1-dy/h,\qquad
 H(y)=\frac{a^2F(r)}{r^2 f}
     =\frac{u_r^2-\mu u_r^3-k}{f},\qquad 0\le y\le h .
$$

The conserved angular momentum per Killing energy is
$a\sin\alpha/\sqrt f$. Thus $H(0)=1$, $H(h)=D$ and the null
flight time integrand is $dt/dr=1/(F\sqrt{1-XH})$. Require
$X\max H<1$ for each ray. Using $W_a=\gamma d/(a\sqrt f)$,
$dy=(ha/d)\,dr/r^2$ and $d\tau_a=\sqrt f\,dt$ gives

$$
 P=\int_0^h\frac{dy}{H(y)},\qquad
 P L_X=\int_0^h\frac{dy}{H(y)\sqrt{1-XH(y)}} .
$$

Every candidate $H$ is a nonconstant polynomial of degree at most
three. Since $u_r>0$, the derivative of $u_r^2-\mu u_r^3$ in $u_r$
shows that the only possible interior critical point is a strict
maximum at $u_r=2/(3\mu)$ for positive mass. The minimum is at an
endpoint.

## What finitely many rays distinguish

Let $\ell(v)$ be the length in $y$ on which $H(y)\ge v$. It is
continuous, equal to $h$ below the smaller endpoint and zero above
the maximum. For two candidates integrate up to their larger maximum
$V$. Put $b_n=\binom{2n}{n}/4^n$. Expansion of the square root and
integration of the powers of $H$ by their level sets give

$$
 \frac{P(L_X-1)}{X}
 =\frac h2+\int_0^V \ell(v)K(X,v)\,dv,\qquad
 K(X,v)=\sum_{n\ge2}(n-1)b_n X^{n-1}v^{n-2}.
$$

The expansion converges uniformly for each tested $XV<1$.
Represent $h/2$ by an atom of mass $h$ at a separate point preceding
the positive $v$ axis, where the kernel has value $1/2$. For two
candidates the difference of the atom masses equals the difference
of their lengths near zero. This adds no change of sign.

For strictly increasing positive $X$ and strictly increasing column
locations, every square determinant of this kernel is positive.
Indeed truncate the sum and expand by Cauchy–Binet. Each term with
ordered exponents is a positive coefficient times two generalized
Vandermonde determinants. For positive increasing nodes and strictly
increasing nonnegative integer exponents these determinants are
positive. A linear combination of $m$ such monomials has at most
$m-1$ distinct positive roots unless zero, by division by the
lowest power and Rolle's theorem inductively. Thus the determinant
has constant sign, positive by taking successively separated nodes
$\epsilon^{m-1},\ldots,\epsilon,1$ for small positive $\epsilon$.
When the atom is present its first column uses exponent zero in
$X$ and the other columns use positive powers. Expansion along the
atom in the coefficient matrix gives the same positive minors.
A positive term occurs for sufficiently long truncations and
persists in the limit.

Consequently if $\ell_1-\ell_2$ has at most $s$ changes of sign,
equality of $s+1$ distinct oblique readings forces identical
lengths. To see this, take one column location at each actual sign
change, using a point of the zero interval if necessary. Append one
variable column and use as many of the measured $X$ rows as there
are columns. The determinant changes sign precisely as the variable
point passes each fixed column, by strict positivity after sorting.
Up to an overall sign it agrees with the difference wherever that
difference is nonzero, including any unequal atom. Its integral
against a nonzero difference is strictly positive. But expansion
along the variable column expresses this integral as a linear
combination of the measured differences, all zero.

## Counting possible sign changes

**Between the endpoint values.** For $1\ne D$, measure distance
from the higher end into each interval, reversing $y$ if needed.
At every level strictly between the endpoints the superlevel set
extends from that end to a unique crossing. Its length is the
crossing coordinate. Equal lengths require the two oriented cubics
to coincide there. Their difference vanishes at zero because their
higher endpoints agree. Unless identical it has at most two further
roots. An equality at the higher level with positive width also
uses one of those roots. Identical oriented polynomials reach the
lower endpoint at the same first crossing and give identical
profiles. Below the lower endpoint the length difference is constant.

Above the higher endpoint, if at most one candidate has an interior
maximum, the length difference has fixed sign or vanishes. When just
one has a peak its width at the higher endpoint is positive, so
there is no extra change there. This proves the three-angle result.
For $1=D$ every admissible profile must peak inside because it is
nonconstant and has no interior minimum.

**Above both endpoint values.** Consider two profiles with interior
maxima. For either write $r_0=y-y_{\rm peak}$. The cubic is exactly

$$
 H=H_* - r_0^2/h+c r_0^3,\qquad c=\mu d^3/(f h^3)>0 .
$$

At a level $v$ above the endpoints and below the peak let
$w=\ell(v)$ and $u=c^2 h^2 w^2/4$. In the variable $z=ch r_0$ the
crossings satisfy $z^3-z^2+c^2h^3(H_*-v)=0$. Write them as
$p\pm\sqrt u$. Subtraction gives $3p^2-2p+u=0$. The branch from
zero width has $p=(1-\sqrt{1-3u})/3$. The right crossing is before
the extrapolated minimum at $z=2/3$, so $u<1/4$ (at that minimum
the other crossing is $-1/3$). The third root is $1-2p$. Their
product gives

$$
 v=H_*-\frac{g(u)}{c^2h^3},\qquad g(u)=2p(1-2p)^2,\qquad
 \frac{dv}{d(w^2)}=-\frac{g'(u)}{4h},\qquad
 g'(u)=\frac{1-4u}{\sqrt{1-3u}} .
$$

The logarithmic slope $u g''(u)/g'(u)$ decreases strictly. Its
derivative is $-4/(1-4u)^2+3/[2(1-3u)^2]<0$. Thus the ratio of
$g'$ at two different positive multiples of $w^2$ is strictly
monotone. The two level functions of $w^2$ have equal derivatives
at most once, or the multiples coincide and the derivatives are
proportional. By Rolle's theorem the functions intersect at most
twice unless identical. Positive common widths therefore give at
most two more sign changes. Beyond the smaller peak only one
profile contributes. Identical level functions give identical
widths throughout this upper range. In total there are at most
four changes, proving sufficiency of five oblique rays.

## Returning to the physical quantities

Equal length functions give equal $h$. For distinct endpoints the
crossing argument recovers the entire polynomial. For tied endpoints
the width function determines $H_*$ at zero width and then $c>0$
from the strictly decreasing $g'$ at any interior width. The two
crossings at level one on either side of the peak fix its position.
Hence the common polynomial has a fixed orientation in both cases.

The extrapolated minimum at $u_r=0$ is the unique stationary point
with positive second derivative $2/h$. The other possible stationary
point has second derivative $-2/h$. If the minimum occurs at
$y_0>h$, recover

$$
 d=h/y_0,\quad f=d^2/h,\quad k=-fH(y_0),\quad \mu=1-f-k,\qquad
 a/T_a=\sqrt h/P,\quad b=a/(1-d),\quad
 \Lambda T_a^2=3kP^2/h,\quad M=\mu a/2 .
$$

The extrapolation is a polynomial operation. It requires no
observer at infinity. The identification of this Λ with a physical
cosmological term requires the stated geometry, work and clock
calibrations and the [stress convention](../../../volume_readout/VACUUM.md).

## Can the charge comparison be withheld?

**Yes.** Keep the calibrated angles, the null paths and the single
inner clock. Omit the charging apparatus entirely. For each candidate
define $P=\int_0^h dy/H$ as a positive geometric number. Set
$s=y/P$, $G(s)=H(Ps)$ and $l=h/P$. Then

$$
 \int_0^l\frac{ds}{G(s)}=1,\qquad
 L_X=\int_0^l\frac{ds}{G(s)\sqrt{1-XG(s)}} .
$$

The determinant argument applies to the observed $(L_X-1)/X$ with
the lengths in $s$ and the atom of mass $l$. Candidates may have
different $P$. Their oriented cubics in $s$ obey the same crossing
bound. For the peak argument put $A=P^2/h$. The cubic about its
peak has quadratic coefficient $-A$ and positive cubic coefficient
$C=cP^3$. In the width formula replace $h$ by $1/A$ and $c$ by
$C$. The proof allowing different peak coefficients on the two
profiles works unchanged. When endpoints tie, the derivative of
the common level function at squared width zero is $-A/4$.
This determines $A$ and the remaining width curve determines $C$.
These are consequences of equal length functions, with no need to
measure their derivatives. Thus the same finite angular readings
fix $G$.

At its extrapolated minimum $s_0$, $A=G''(s_0)/2$. Consequently

$$
 d=l/s_0,\quad f=1/(A s_0^2),\quad k=-fG(s_0),\quad
 a/T_a=1/\sqrt A,\quad \Lambda T_a^2=3kA,\quad P=lA .
$$

With the stated charge and work calibration, the observers can
therefore test the independent prediction $W_aT_a/\gamma=lA$.
The inference of curvature uses the clock, angle and propagation
assumptions and the spherical vacuum branch alone.
