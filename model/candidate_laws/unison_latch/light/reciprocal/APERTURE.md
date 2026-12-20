# Can a different exposure recover the missing entropy?

**Changing how a reading averages time cannot close this particular
gap.** Consider the six readings [receiver 8 can predict](SKY_FLUX.md)
on an individual settled Latch history. Under the [direct Maxwell
interpretation](VACUUM.md), let the detector use any one of the smooth
temporal averages below. For a nonzero displacement, its outcome
entropy slope is strictly smaller than the conformal modular slope.
With a fixed finite gain there is a uniform gap. The fraction **3/5**
belongs to the quartic instrument only.

The argument also gives a **joint prediction for two different areas**.
Even if a reconstruction reaches the smallest possible loss on a
past light cone, the same field cannot reach the smallest
fixed-volume deficit. Both statements concern the proposed 3+1D
description. No new settlement or gravitational measurement enters.

## 2a · What does the clock average?

Keep the [free Maxwell sky, rest frame and gain](BEAM.md). Centre
the clock interval at zero. With light speed one write

$$
 f(s)=X(s,0),\quad M=\int_{-L}^L k(s) f(s)\,ds,\qquad
 \int_{-L}^L k(s)\,ds=1 .
$$

Use one real kernel for all six components. Allow smooth kernels
supported strictly inside the interval, or smooth on the closed
interval with both value and first derivative zero at the ends,
extended by zero. This includes the original quartic. A point
reading lies outside this class. Put

$$
 \tau=\log\frac{L+s}{L-s},\qquad W(s)=\frac{ds}{d\tau}
      =\frac{L^2-s^2}{2L},\qquad u(\tau)=k(s)/W(s),\qquad
 N=\int_{\mathbb R}(u^2+u'^2)\,d\tau .
$$

The prime on $u$ denotes a derivative in $\tau$. The endpoint
conditions give exponential decay of $u$ and its derivatives.
This is the dimensionless time on the central line of a
[conformal diamond](https://arxiv.org/abs/1102.0440), with one
unit of modular parameter corresponding up to orientation to
$2\pi$ units of $\tau$. See also [Martinetti and Rovelli](https://arxiv.org/abs/gr-qc/0212074).
No identification with a Latch tick follows from the change of
variables.

## How the six components constrain the cone

At each radius project the screen vector $R_n X$ on the past cone
orthogonally onto the six patterns
$R_n H=(I-nn^t)H_E-n\times H_B$ with constant vectors $H_E,H_B$.
Their integrated norm squared is $8\pi |H|^2/3$. The coefficients
at radius $r$ are

$$
 H(r)=\frac{3}{r^3}\int_0^r y^2 f(L-2y)\,dy.
$$

To verify this take a transverse electric contribution $e$ from
bearing $v$, with magnetic part $v\times e$. Write $c=n\cdot v$.
Its screen vector is $(1+c)e-(n+v)(n\cdot e)$. The azimuthal
average at fixed $c$ is $(1+c)^2 e/2$. Applying the same calculation
to the dual field gives the magnetic coefficient since the dual
screen vector is $n\times R_n X$. Average in $dc/2$, divide by
the mean squared pattern norm $2/3$, and substitute
$y=r(1+c)/2$. The phase at the ray point is $L-2y$.
Averaging over $v$ gives the stated formula. Angular modes outside
this projection can add to either loss.

It follows that $f(L-2r)=H+rH_r/3$. Integrating the reading by
parts gives

$$
 M=\int_0^L b H\,dr,\qquad
 b(r)=\frac43[k(s)+r\,\partial_s k(s)]
     =\frac{4r}3(u+u'),\qquad s=L-2r.
$$

Keep the [two weights](BEAM.md) $w=r^3(L-r)/L$ and $A=Lr(L-r)$.
The first integrates the conformal energy $K$, the second the
affine sky loss $D/g$ under the stipulated positive null response
$g$. For any $\lambda\ge0$ projection and Cauchy–Schwarz give

$$
 K+\lambda D/g\ \ge\
 \frac{8\pi |M|^2}{3\int_0^L b^2/(w+\lambda A)\,dr}.
$$

For $D/g$ alone replace the denominator weight by $A$.
These bounds are sharp for smooth compactly supported kernels.
Take $H$ proportional to $bM/(w+\lambda A)$ with the normalization
fixed by the reading. Recover $f$ by differentiation as above.
The transverse profile
$\tfrac32[(I-vv^t)f_E(s)-v\times f_B(s)]$ gives exactly this
dipole and no other screen pattern. Indeed, integrating at fixed
$n\cdot v$ gives $(1+c)^2 R_n f/2$ before the factor $3/2$.
One can restrict the fields to the diamond with finite energy
outside it. On the central slice take smooth vector potentials for
each divergence-free field on a larger ball, multiply the potentials
by cutoffs equal to one near the ball and take curls. Finite
propagation preserves the diamond. These smooth compact initial data
also have finite photon norm.

At $\lambda=0$, $d\tau/dr=-L/[r(L-r)]$ gives
$\int b^2/w=16N/9$ since $\int uu'=0$. Thus

$$
 \boxed{K\ge \frac{3\pi}{2N}|M|^2.}
$$

For the quartic window, $u=15\,\mathrm{sech}^2(\tau/2)/(8L^2)$
and $N=45/(4L^4)$. This recovers $K\ge C|M|^2/2$.

## What would two area comparisons have to satisfy?

Keep that quartic exposure. Here $b=20w/L^4$. In units of
$C|M|^2$, the lower bound on $K+D/g$ is

$$
 \left(40\int_0^1\frac{x^5(1-x)}{1+x^2}\,dx\right)^{-1}
 =\frac{1}{40(\tfrac12\log 2+\pi/4-67/60)}
 \simeq1.63344.
$$

The separate minima sum to $1/2+21/20=1.55$. The larger joint
floor is attained by the smooth dipole $H$ proportional to
$r^2 M/(L^2+r^2)$, normalized by $\int bH=M$. Its time profile
extends smoothly through both endpoints. This checks both a
proposed fixed-volume area loss $gK$ and a proposed affine loss
$D$ on the **same source**, if both response rules and the
common calibration hold. The two cuts are different. Adding their
losses here tests a pair of predictions and defines no new area.

## How the same exposure sets a noise floor

For a single component write $V$ for its Maxwell vacuum variance.
The [direct vacuum comparison](VACUUM.md) has two-point function
$\hbar/[\pi^2(s-t-i0)^4]$ at the origin. This follows by integrating
$\hbar p^3 e^{-ip(s-t-i0)}/(6\pi^2)$ over positive wave numbers $p$.
All distinct component covariances vanish by rotational symmetry and
parity. With $\widehat u(\omega)=\int e^{i\omega\tau}u(\tau)d\tau$,

$$
 Q=\frac{6\pi^2 V}{\hbar}
 =\int_{\mathbb R}\frac{d\omega}{2\pi}
 (1+\omega^2)\,\pi\omega\coth(\pi\omega)\,|\widehat u(\omega)|^2 .
$$

For the derivation set $s=L\tanh(\tau/2)$ and
$t=L\tanh(\sigma/2)$. The two integration measures and kernels
contribute $u(\tau)u(\sigma) W(s)^2W(t)^2$. The weights cancel
the corresponding factors of the fourth power in the denominator,
leaving $[16\sinh^4((\tau-\sigma-i0)/2)]^{-1}$. Take the boundary
value from negative imaginary time for the first coordinate and
positive for the second. This prescription keeps the coincident
terms. One can first take compact support, then cut off the
exponentially decaying tails in $\tau$. For the stated endpoint
conditions the cutoffs also converge in the physical time norm
with two square-integrable derivatives, since $k=O((L-|s|)^2)$.

Put $h(z)=-1/[4\sinh^2(z/2)]$. The last kernel is
$h^2=(h-h'')/6$ with the same boundary prescription. For
$h(x-i0)$ shift the transform contour up by $2\pi i$.
The vertical edges decay, the top integral has multiplier
$e^{-2\pi\omega}$ and the pole at zero contributes $2\pi\omega$
from the principal part $-1/z^2$. Thus the even part of the
transform is $\pi\omega\coth(\pi\omega)$, with value one at zero.
The two derivatives give the factor $1+\omega^2$.
Only the even part enters for real $u$.

## The missing entropy persists

Use the same [mixture of a vacuum and a coherent displacement](VACUUM.md)
and the same Gaussian outcome law with variance $2a^2$ in field
units. Independent additive noise requires $V\le 2a^2$. For
$M\ne0$ compare $s_{\rm meter}=|M|^2/(4a^2)$ with
$s_{\rm mod}=2\pi K/\hbar$. Then

$$
 \frac{s_{\rm mod}}{s_{\rm meter}}
 \ \ge\ \frac{12\pi^2 a^2}{\hbar N}
 \ \ge\ \frac{Q}{N}>1.
$$

Indeed, Parseval gives the same integral for $N$ without the
hyperbolic factor. That factor exceeds one away from frequency
zero. A nonzero square-integrable function cannot be supported
only there. For the quartic window $Q=75/(4L^4)$, giving the
earlier $5/3$.

**A uniform bound at fixed gain.** The partial fraction expansion

$$
 \pi\omega\coth(\pi\omega)-1
 =2\omega^2\sum_{n=1}^\infty (n^2+\omega^2)^{-1}
$$

follows by logarithmic differentiation of the product for
$\sinh(\pi\omega)/(\pi\omega)$. As
$(1+\omega^2)/(n^2+\omega^2)\ge1/n^2$, it gives
$Q-N\ge(\pi^2/3)\|u'\|_2^2$. Normalization gives
$1=\int W^2u\,d\tau\le (2L^2/3)\|u\|_\infty$.
Integrate the derivative of $u^2$ on both sides of its maximum
and apply Cauchy–Schwarz to obtain
$\|u\|_\infty^2\le\|u\|_2\|u'\|_2$.
Consequently $\|u'\|_2^2\ge81/(16L^8 N)$. Since
$N\le Q\le12\pi^2 a^2/\hbar$,

$$
 \boxed{\frac{s_{\rm mod}}{s_{\rm meter}}-1
       \ \ge\ \frac{3\hbar^2}{256\pi^2 a^4 L^8}.}
$$

This bound need not be sharp. At the [example calibration](beam.json)
with $\hbar=1$, $L=1/4$ and $a^2\simeq42.283$, it requires at
least 4.35 percent of the meter slope in addition to that slope,
whatever admissible time response is chosen.

**Control with unbounded gain.** Take $u_T(\tau)=c_T u_*(\tau/T)$
with a nonnegative smooth bump positive at zero. Normalize the
kernel as above. Then $c_T$ tends to a finite positive constant.
Both $N$ and $Q$ grow linearly in $T$ and $Q/N\to1$ by frequency
rescaling and dominated convergence. At the optimal field and
$2a^2=V$ the ratio tends to one. This changes the gain and uses
resolution arbitrarily near the tips of the diamond. It gives
no equality at any fixed finite calibration.

## Consequence for the law search

Changing only the temporal weight of the six channels cannot
supply the complete first-law pairing in this direct quantum
description. A different reference, a different entropy, or more
accessible comparisons could change the result. For example, a
new measurement could probe the field profile within one exposure
and distinguish the constant and quadratic continuations. The
[two-offer comparison](OFFERS.md) checks the proposed time
moment against the law and the joint quantum noise.
The mathematics does not identify the Latch opening with a vacuum,
establish the clock aperture, or exclude a classical surface model.
[Checks of the normalizations](test_aperture.py) use analytic fields
and do not add observations to the [archive analysis](SKY_FLUX.md).
