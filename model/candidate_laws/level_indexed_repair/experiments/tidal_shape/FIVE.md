# Can a turning formation measure tides?

**2a and 2b · Conditional measurement and a failed preparation.**
O watches five free probes. Three define a local frame. If the other
two move through that frame in independent directions, O can separate
rotation from gravitational stretching. O needs no gyroscope, agreed
clock rate or known launch speed. The price is a test of the relative
motion of the two extra probes. On the existing six-home work survey
that test fails.

## What O can compare

Use the [pilot phase](README.md) $\phi$ as read at O. At each phase
mark O needs the local squared separations of the six bodies, in O's
rest frame. Withhold the range between tips 4 and 5. A remote receipt
order alone cannot supply these measurements. Allow an arbitrary
smooth positive range multiplier $g(\phi)$ common to all pairs here.
Each other observer can have its own multiplier.

In the proposed local description let $J$ contain the three independent
infinitesimal separation columns in nonrotating axes and $B$ the two
extra columns. Write $A=gJ$, $X=gB$. From the fourteen squared ranges
use $G_{ij}=(D_{0i}+D_{0j}-D_{ij})/2$ on the first three tips and
the same formula for $H$ between the first three and the extra two.
Then

$$
 G=A^TA,\quad H=A^TX,\quad C=G^{-1}H=J^{-1}B.
$$

Check positive definiteness of $G$. The diagonal of $H^TC$ must
reproduce the two extra squared radii. Its off-diagonal predicts
$D_{45}=D_{04}+D_{05}-2(H^TC)_{12}$. Apply these checks through the
second derivative. All derivatives below are in O's pilot phase.

## How two motions determine the correction

Assume the local deviation equation for all five probes with the
same symmetric response $K$ per unit squared proper time of O.
Let $\omega=d\phi/d\tau>0$, $\rho=(\log\omega)'$ and $r=(\log g)'$.
The equation is $J''+\rho J'=KJ/\omega^2$, and likewise for $B$.
With $\alpha=\rho/2-r$, multiplication by the common gain gives

$$
 A''+2\alpha A'=(K/\omega^2+\lambda I)A,\qquad
 \lambda=g''/g+2\alpha r
$$

and the same equation for $X$. Write $U=A^{-1}A'$ and
$GU=G'/2+S$ with $S$ skew. Substitute $X=AC$ and subtract the
equation for $A$ times $C$. For $V=C'$ this gives

$$
 (S+\alpha G)V=-\tfrac12(G C''+G'V).
$$

These are six scalar checks on four unknowns. For two possible
solutions, multiply their difference on a nonzero column $v$ by
$v^T$. Skew symmetry leaves only $\delta\alpha\,v^TGv=0$.
Then $\delta S$ kills both columns. A nonzero three-dimensional
skew matrix has a one-dimensional kernel. Thus two independent
columns force the same $S$ and $\alpha$. Reject inconsistent data.

Now differentiate $G$ twice. Subtract the velocity product, add
the phase correction and remove one third of the trace times the
identity, denoted by $\operatorname{tf}$. The result is

$$
 T=\operatorname{tf}\left(G^{-1}
 [G''/2-U^TGU+\alpha G']\right)
 =J^{-1}\operatorname{tf}(K/\omega^2)J.
$$

For pilot direction $a$ in the probe basis the corrected reading
is $Y=3a^TGTa/(a^TGa)$. Use this in the [three-observer test](README.md)
in place of the raw second shape derivative. The [earlier test](OBLIQUE.md)
needed a restriction on initial velocity. This calculation permits
initial shear and rotation. The pilot direction still needs a bearing.

## What can go wrong

* Collinear columns can hide spin. The [exact control](five.py)
  gives identical range values, slopes and accelerations for a
  spinning formation in zero tide and a differently moving formation
  with $K=\operatorname{diag}(1,1,0)$. An independent acceleration
  of just one extra tip can also fail the six equations even when all
  spatial tests pass.
* A scalar tide can remain hidden even for independent columns.
  Take $J=I$, $B=\phi(e_1,e_2)$, $g=1$, $\phi=\tau$ in zero tide.
  For $K=I$ take $J=\cosh\tau\,I$, $B=\sinh\tau(e_1,e_2)$,
  $\phi=\tanh\tau$, $g=1/\cosh\tau$. These give identical scaled
  ranges at every shared phase. A separate duration or ruler
  calibration could distinguish them.
* For resolution, multiply the six equations on the left by
  $G^{-1/2}$ and set $P=G^{1/2}V$, $W=G^{-1/2}SG^{-1/2}$.
  At fixed $P$ a change in the right side obeys
  $\|\delta Z\|_F^2\ge\sigma_2(P)^2|\delta w|^2+
  (\delta\alpha)^2\|P\|_F^2$, where $\delta w$ generates
  $\delta W$ by cross product. This follows by summing squared
  perpendicular velocities along the two singular directions.
  Require a positive lower bound on the smaller singular value.
  Include uncertainty in $P$ through $(W+\alpha I)\delta P$.
  For measurements at phases $0,h,2h$ with absolute errors $d$
  and third derivatives bounded by $M$, the second difference over
  $h^2$ has error at most $4d/h^2+Mh$ at zero by averaging the
  second derivative. Propagate range, derivative, phase and
  finite-size errors through the inverses before accepting a sign.

## What 18 measures

Reopen the [three q97 surveys](../source_cone_geometry/free_release/ow26_closure/enclosed_current/free_path/source_bearing/nested_echo/ordinary_passage/clock_sweep/higher_dose/signed_clock/source_transfer/source_reading/adjacent_response/same_flight_prices/work_chart/source_meter/source_profile/exterior_flights/bearings/two_stars/sky/joint/README.md)
at observer 18's credits 54, 56 and 54 on separate preparations.
Choose tips 7, 35, 20, 2 and 9. With all six purchases the squared
residual heights of 2 and 9 exceed 10,012 and 5,431 counts respectively
in units of 1/12,960. The residual two by two determinant is positive
on every preparation. Preserving these work distances exactly requires
five spatial dimensions. This tests one work instrument.

Using only the external purchases projects 18 and 9 onto the four
external positions. Both height checks and the reserved range pass,
but the two weighted averages in that survey impose

$$
 C=\begin{pmatrix}-3&-1\\-3&-1\\-1&0\end{pmatrix}.
$$

Any smooth movement of the four positions preserving those averages
gives $V=0$. The three separate surveys provide no time derivatives.
Changing the purchase size alone leaves the same limiting weights.
The next comparison needs two independently tracked moving tips and
a reserved range on the same history.

Run **python3 -IBS five.py**. The 32 constructed releases recover
the traceless response, spin and clock correction and predict the
reserved range through second order. Separate controls test height,
rank, acceleration and the scalar ambiguity. Only the last survey
check uses measured Level 202 books.
