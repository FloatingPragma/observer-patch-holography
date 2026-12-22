# What do the return times say about a three-dimensional interior?

**A spherical cap in three spatial dimensions describes the observed
time bins.** The same bins also fit motion on a two-dimensional
surface. There are two independent tests of an interior interpretation.
One compares a proposed central clock with actual imported records.
The other asks whether a signal could travel through that centre.
Both exclude specific assignments. An explicit pair of geometries
then shows why even perfect boundary timing can leave expansion open.

[Reader](optical.py) · [Inputs and numerical results](optical.json) ·
[Lean implications](Cap.lean) · [Tests](test_optical.py) ·
[Independent curvature calculation](test_tensor.py)

## 1 and 2a · The measured times

Use the [signed bearing sweep](../exchange/DEPTH.md). Each of 24
initial contacts is pulsed in both directions on fully settled L0
spheres with shared meter errors. At each of the other 29 contacts
take half the signed difference of the electric closes through 25.
Count writes from the first close. The first difference above
$10^{-8}$ gives the lag, unchanged with thresholds from $10^{-10}$
to $10^{-6}$ at the tested endpoints. All 20 receivers have the same
records. The 696 comparisons share launches.

Recover the angular chart from the imaginary trace differences on
writes two and three. Put a contact at the normalized sum of its
two corner directions. This localization is an assumption. The
round midpoint cosines match the measured chart within
$7.5\times10^{-15}$.

| Separation | Directed comparisons | First visible lag |
|---|---:|---:|
| 36°, 60° | 192 | 1 |
| 72°, 108°, 120° | 288 | 2 |
| 144°, 180° | 120 | 3 |
| 90° | 96 | none through 25 |

A silent orientation can arise by cancellation. No travel-time
bound uses those 96 cases. In the [separate reply runs](README.md)
the two exits lie at 60° and 60° for 4, 120° and 120° for 14,
180° and 144° for 11. For each pair both angles give the same
predicted bin. The actual outbound sensitivity and the change back
at the sender give that bin in each case. The data compare a
difference of possible responses. Reading a single noiseless
one-way ray would require more.

## 2b · What assumptions buy a curvature test?

Use aligned clocks, equal stationary periods, unit propagation speed
and launch at the first close. Assume immediate visibility at the
first sample at or after the fastest admissible arrival. A lag $d$
then means $d-1<D\le d$ in wall periods. This last hypothesis
gives a **lower** bound on distance. Delayed detection removes it.
The [separate speed comparison](SUPPORT.md) allows delayed detection
and uses only deadlines. No scheduler time has been measured as a
physical duration.

Take an optical spatial metric
$a^2(d\chi^2+\sin^2\chi\,d\Omega_2^2)$ on
$0\le\chi\le\chi_b\le\pi/2$. Write $x=\sin\chi_b$, $b=\cos\chi_b$,
$R=ax$. Great-circle distance on the unit three-sphere follows
from the endpoint dot product $b^2+x^2\cos\theta$. A shortest arc
stays inside the cap since normalizing a convex combination cannot
decrease its last coordinate below $b$. At antipodes on the equator
one may choose an equatorial arc. Exclude exterior shortcuts. Then

$$
 D(\theta)=R f_\theta(x),\qquad
 f_\theta(x)=2\arcsin(x\sin(\theta/2))/x .
$$

Two measured witnesses suffice. Launch 0 reaches 3 at 60° in bin
one and 10 at 144° in bin three. Thus
$2/f_{144}<R\le1/f_{60}$. Applying sine after doubling
$\arcsin(x/2)$ gives $\sin^2 72^\circ>1-x^2/4$, hence

$$
 x^2>(3-\sqrt5)/2.
$$

The [finite proof](Cap.lean) verifies this strict cutoff. The flat
limit gives $f_{144}/f_{60}=2\sin72^\circ<2$. Negative curvature
replaces arcsine by inverse hyperbolic sine, whose concavity
decreases the ratio further.

Conversely the same interval gives all visible bins. For increasing
angular separations the ratio of the larger $f$ to the smaller
increases with $x$. Its logarithmic derivative in $\log x$ is a
difference of $\tan y/y$ with $y=\arcsin(x\sin(\theta/2))$.
At $x=1$ the ratios $f_{144}/f_{72}$, $f_{120}/f_{60}$ and
$f_{180}/f_{60}$ are 2, 2 and 3 respectively. Monotonicity in
angle gives the remaining inequalities. The overall open limits
for $R$ are 0.79577 and 0.98363, rounded. This is a retrospective
description of the bins. We have no independent absolute ruler.

* For $x=\sqrt3/2,\ R=0.95$ the 60° and 144° times are 0.983 and 2.123.
* A round surface of radius 0.90 gives $D=0.90\,\theta$ in radians
  and the same visible bins.
* A flat ball of radius 1.15 also works if the launch precedes its
  first recorded close by 0.16 periods. Use
  $\lceil2(1.15)\sin(\theta/2)-0.16\rceil$ for distinct stations.
  A shift in the acquisition phase can mimic the curvature test.

The cap would require a speed above one wall radius per period.
The fitted first two angular bands give 0.34621. Treating that
coefficient as a universal front speed contradicts this cap fit.

## A conditional gravity prediction that the records can test

A static interior with this optical geometry has the form

$$
 ds^2=F^{-2}[-dt^2+a^2(d\chi^2+\sin^2\chi\,d\Omega_2^2)],
 \qquad F=1+q(\cos\chi-b)=A+q\cos\chi .
$$

The affine form in cosine follows for a static isotropic fluid by
equating radial and tangential pressures, giving
$F''=\cot\chi\,F'$. The wall clock sets $F(\chi_b)=1$.
In an orthonormal frame, the Einstein tensor gives

$$
 8\pi G a^2\rho=3(A^2-q^2),\qquad
 8\pi G a^2 p=-A^2+2Aq\cos\chi+3q^2.
$$

Vanishing pressure at the wall on the positive branch gives
$1=4qb+3q^2(1-b^2)$ and $q=1/(2b+\sqrt{b^2+3})$.
This is the uniform-density Schwarzschild interior in optical
coordinates. See [the CQG discussion of conformal spheres](https://doi.org/10.1088/1361-6382/adfe4f)
and [Martin and Visser](https://arxiv.org/abs/gr-qc/0306038).
At areal radius $r=a\sin\chi/F$ the squared radial gradient
is $(A\cos\chi+q)^2$. The boundary compactness is
$x^2(A^2-q^2)$, about 0.411 in the example. All matter here is
inferred by imposing the Einstein equation. No source has been
weighed by Relay.

**Clock test.** Suppose home 1 supplies the wall clock and its
neighbor 5 is the stationary centre. This placement of clock
stations is an additional proposal. The midpoint construction
locates contact readings separately. Suppose both active reference
periods are equal in proper time. Wall time per centre write,
relative to wall time per wall write, must be

$$
 Z=1+q(1-b)>1.0615495.
$$

All 327 reply runs contain at least 37 active writes. Use only the
first 36. Each [commitment](../../unison/versions.py) imports the
preceding neighbor roots. Assign the close at home $i$ the affine
time $a_i+k b_i$ with arbitrary offsets and positive periods.
Precedence of 1's first close before 5's second and 5's 35th before
1's 36th implies

$$
 a_1+b_1\le a_5+2b_5,\qquad a_5+35b_5\le a_1+36b_1,
 \qquad Z=b_5/b_1\le35/33\simeq1.060606.
$$

The two bounds conflict. A difference of order one part in a
thousand in the proper-period calibration could matter at the
cutoff. A different placement, material stress or timing model
remains possible.

**Travel test.** Give imports the very same causal speed and
localization. The copy path from 1's first close via 5's second
to 1's third requires $2L\le2$, with $L$ the wall-to-centre time.
In any static spherically symmetric ball the 144° endpoints can
also communicate through the centre, so $2<D_{144}\le2L$.
This is impossible even without proper-period equality. The
contradiction concerns an adjacent centre and wall with the
first-visibility interpretation. It does not exclude all 3D maps.

## Two volume histories invisible to these boundary clocks

Even dropping the proposed central placement, what do the boundary
times predict about expansion? Use the example cap above. For
$u=\cos\chi$ and $|t|\le18$ take

$$
 F_\eta=1+q(u-b)+\eta(t/18)(1-u)(u-b)^2,
 \qquad \eta\in\{-0.01,0,0.01\}.
$$

These are explicit alternative effective metrics. Within each
triplet their null paths, wall and central clock rates, and wall
area agree. The perturbation and its first radial derivative vanish
at the wall. On the uniform-density reference this preserves zero
wall pressure and radial flux. It need not preserve isotropy or
constant density inside. A second reference with $q=0$ gives equal
central and wall periods and has negative pressure at the boundary.

For markers stationary in the displayed chart, compare the radial
proper length and proper volume on the slices orthogonal to their
four-velocity,

$$
 \ell=a\int_0^{\chi_b} F_\eta^{-1}d\chi,\qquad
 V=4\pi a^3\int_0^{\chi_b}\sin^2\chi\,F_\eta^{-3}d\chi .
$$

Both derivatives have sign opposite to $\eta$ by differentiation
under the integral. For $q=0$ the rising case goes from 5.09250 to
5.09547 in volume, the falling case reverses this, and the static
case stays at 5.09399. These are examples in optical units. No
observer has measured those volumes.

**Energy check.** In units of $a^{-2}$ the orthonormal Einstein
components, with dots in $t$ and primes in $\chi$, are

$$
\begin{aligned}
 H&=3[(a\dot F)^2-(F')^2],\\
 G_{00}a^2&=3F^2+2F(F''+2\cot\chi F')+H,\\
 G_{11}a^2&=-F^2-4F\cot\chi F'-H,\\
 G_{22}a^2=G_{33}a^2&=-F^2-2F(F''+\cot\chi F')-H,\\
 G_{01}a^2&=2aF\dot F'.
\end{aligned}
$$

Here $\ddot F=0$. The [metric-only check](test_tensor.py) computes
curvature from the Christoffel symbols at 72 points. A uniform
bound also works. On $1/2\le u\le1$ the polynomial multiplying
$\eta t/18$ and its first two $u$ derivatives have absolute bounds
$1/8,3/4,3$. Thus the changes in $F,F',\cot\chi F',F''$ are at
most 0.00125, 0.0075, 0.0075, 0.0375. With $a<1.1$, $q<0.36$
and $F<1.182$, each diagonal entry above changes by less than
0.16 and the flux stays below 0.002. The unperturbed density minus
the largest absolute pressure exceeds 1.34 in both examples.
Thus density exceeds the largest absolute pressure plus twice the
absolute flux everywhere. This suffices for the dominant energy
condition by bounding the spatial energy current of any timelike
observer by its time component.

These are alternatives for the indicated optical data only. They
supply stress tensors and a choice of stationary markers. They
cannot turn the failed central assignment into a successful one.
A clock or material ruler strictly **inside** the interval, or an
independent measured source tied to its metric response, could
distinguish these interiors. Boundary arrival times and the
agreed order alone leave the sign open.

## The smallest additional clock comparison for this pair

[Prediction](interior_clock.py) · [Numbers](interior_clock.json) ·
[Quadrature and resolution checks](test_interior_clock.py)

Use the wall period as the unit. The [clock-compass
approach](https://arxiv.org/abs/1805.10673) suggests comparing
proper intervals. Here a single stationary intermediate clock
suffices to separate these examples if radial localization and
subperiod timing are independently established.

Have the wall observer exchange three immediate echoes with the same
marker. The marker reports its own clock at each reflection.
Use equal gaps $s=16$ between the three echo midpoints in wall time.
At a fixed radial marker both radial legs cost the same constant
$L=a(\chi_b-\chi)$, independent of $\eta$. In the equal-lapse
reference the largest modulation occurs at $u=5/6$ since
$(1-u)(u-1/2)^2$ peaks there at $1/54$. Select that marker by
$L=0.506263$ using the assumed cap calibration. The entire exchange
needs $32+2L=33.013$ periods, inside a 35-period window. A constant
readout offset cancels. Changes of path, drift in the reply time
or failure of immediate reflection require their own error bounds.

Write $F=f+\lambda t$ at the marker, with zero at the middle
reflection, $f=1+q/3$ for the centred window and $\lambda=\eta/972$.
Let $T_-$ and $T_+$ be the proper durations before and after it.
Integrating $dt/F$ gives

$$
 T_--T_+=-\lambda^{-1}\log(1-(\lambda s/f)^2).
$$

Its sign follows $\eta$ for any positive middle value $f$ and is
zero in the static limit. A longer **second** duration predicts
increasing volume in this family. If each of the three marker
timestamps has absolute error at most $\epsilon$, the total error
in the difference is at most $4\epsilon$. Wall timing errors and
apparatus variation would add to this allowance.

| Reference | Absolute difference for either nonzero perturbation | Sufficient timestamp error below | Possible whole counts in all three cases |
|---|---:|---:|---|
| Equal central and wall rates | 0.002634 | 0.000658 | 16 and 16 |
| Zero wall pressure | 0.002104 | 0.000525 | 14 and 14 |

The integer example sets the marker to half a tick at the middle
reflection. With that phase the three histories give identical
integer durations for each reference. The ordinary count therefore
does not guarantee discrimination even with ideal echoes. These
are conditional instrument targets for the chosen perturbations.
The current radar records lack an independently localized interior
clock and that fractional timing calibration. No expansion has
been read from them.
