# Can one outer reading check the strength of gravity?

**2b · OW-26 and OW-27 · conditional first-order theorem.** The [two deposits](THIRD_GRANT.md) lie off centre. There is a way to predict mean fall, clock transfer and light bending without assuming a spherical exterior or prescribing its density. Compare an area difference around the source with **one shape reading at an outer marker**. With two independently justified signs, equality forces the response throughout the intervening band. A mismatch gives an error bound.

[Formula checks](mean_field.py) · [Area theorem and source calibration](../../../experiments/tidal_shape/DISPLACED.md) · [Optical conventions](../../../experiments/tidal_shape/BAND.md) · [Earlier spherical test](../../../experiments/tidal_shape/RIGIDITY.md)

## What observers would compare

* Surveyors about O measure loss of boundary area at fixed volume for a ball of radius b, minus the mean loss for two equal balls shifted oppositely by d, with $0<2d<b$. Call the rotation average of this contrast $D_A$. Put $L=d^2/(2b)$ and $M_A=D_A/(8\pi L)$.
* Marker B at surveyed areal radius T obtains $k(T)=Tj_1(T)$ from the signed perpendicular shape response to a tangential pilot. Use the [local comparison](../../../experiments/tidal_shape/OPTICS.md) or [moving visitors](../../../experiments/tidal_shape/VISITOR.md), averaging over radial and tangent orientations. Set $\Delta=k(T)-3M_A$. No acceleration, clock transfer across the band or ray sweep is fitted here.
* Reserve releases by observers at radii r between $b+d$ and T. Each reports initial inward acceleration in areal radius on its own clock. Reserve also pulse ratios, an echo on A's clock at $R=T/2\ge b+d$ and the signed azimuth swept by another ray from A to the ring at B. Survey the markers independently. Match frames, signal identity, direct paths, turnaround delays and local clock units. Use light speed one.

These are first variations about a flat reference in a smooth, regular, static 3+1D **description of the observers' records**. Subscript 1 denotes a derivative in the same preparation contrast. Require differentiable operational readings including the positioning of the apparatus, with rotationally covariant registration. Register radii by area in the spherical comparison. Rotate the whole experiment about O, transform axes back, then average signed readings. For a linearized reading of a perturbation p,

$$
 \int D\mathcal R[g^*p]\,dg=D\mathcal R[\int g^*p\,dg]
$$

with normalized rotation measure. Thus one can use the spherical average of p. This argument excludes averaging magnitudes and selecting the earliest among interchanging paths. Finite views need quadrature control. A finite purchase needs a linear-response or remainder bound.

## Why the area reading is a positive average

Use areal gauge on this averaged comparison. Write $F^2=(dr/ds)^2=1+\epsilon f_1$ for radial proper distance s, and $N=1+\epsilon n$ for relative stationary clock rates to first order. Only differences of n enter. In the notation of BAND let

$$
U=-H_1=r(n'-f_1'/2),\quad V=-e_1,\quad
k=rj_1=r(-f_1+r n'),\quad k'=U+V.
$$

Primes denote radial derivatives. The last equality linearizes the optical identity there. **Assume $U,V\ge0$ from $b-d$ to T.** These are negatives of the radial half trace and full tangential trace of the normalized optical response. Even positive focusing on each of two preparations need not give a positive difference.

Let $W(r)=(b^2-r^2)_+/(2b)$ and
$$
 g(r)=W(r)-\tfrac12\int_{-1}^1 W(\sqrt{r^2+d^2-2rdt})\,dt .
$$
This is L up to $b-d$ and zero beyond $b+d$. In between, the subtracted term is $[b^2-(r-d)^2]^2/(16brd)$. On the inner half of that collar, $g'$ is negative. It equals minus the integral of $(r-dt)/(2b)$ over the missing part of the shifted ball. On the outer half it is positive by the same calculation on the included part. Also $\int_0^\infty r^2g(r)\,dr=0$ by translation of the weight. Therefore

$$
 P(r)=-\int_0^r s^3 g'(s)\,ds
$$

rises from zero to a positive peak at b and falls back to zero at $b+d$ by integration by parts. It vanishes off the collar.

Put $z=-f_1/r^2$ and $m=r^3z/2$. The static geometric identity gives $\delta G_{nn}=2m'/r^2$ with the unit rest normal. The [fixed-volume identity](../../../experiments/tidal_shape/DISPLACED.md#strength-from-the-monopole) and regularity at zero give

$$
 \frac{D_A}{8\pi}=\int g\,m'\,dr
 =\tfrac12\int P'z\,dr
 =\int \frac{P}{r^4}(k-rU)\,dr ,
 \qquad z'=-2(k-rU)/r^4 .
$$

Since $\int P/r^4\,dr=-\int g'/3\,dr=L/3$, **$3M_A$ is a weighted mean of $k-rU$ with positive normalized weight on the collar**. No field equation or exterior density assumption enters.

## What one comparison forces

On $b+d\le r\le T$ monotonicity gives

$$
 3M_A\le k(b+d)\le k(r)\le k(T),\qquad
 0\le\int_r^T U\,ds\le k(T)-k(r).
$$

Negative $\Delta$ beyond error rejects the premises. If $\Delta=0$, both traces vanish throughout the outer band by continuity. Integration gives, for one uniform coefficient $\lambda$,

$$
 f_*=-2M_A/r-\lambda r^2,\qquad
 n=f_*/2+\mathrm{constant},\qquad
 a(r)=n'=M_A/r^2-\lambda r .
$$

Here a is the inward release slope. The mean log clock transfer from u to v is $M_A(1/u-1/v)-\lambda(v^2-u^2)/2$. The [tangent ray](../../../experiments/tidal_shape/DISPLACED.md#a-bearing-test-independent-of-the-uniform-term) from R to $2R$ sweeps an extra $5M_A/(2\sqrt3 R)$ radians. Individual bearings may differ.

For finite $\Delta$ take $\lambda=z(T)-2M_A/T^3$. Write $D(r)=k(r)-3M_A$ in $[0,\Delta]$. Then
$$
 z-z_* =2\int_r^T \left(\frac{D(s)}{s^4}-\frac{U(s)}{s^3}\right)ds,\qquad z_*=-f_*/r^2 .
$$
Bounding the terms separately gives $-2\Delta/3\le r(f_1-f_*)\le 2(\Delta-D(r))$. Since $r^2(a-a_*)=D(r)+r(f_1-f_*)$, the release error is at most $2\Delta/r^2$ and clock-transfer error at most $2\Delta(1/u-1/v)$ for $u<v$. One check independent of the uniform coefficient is
$$
 \left|\frac{R^2}{7}(8a(R)-4a(2R))-M_A\right|\le \frac{18}{7}\Delta .
$$
Use the largest compatible nonnegative $\Delta$ and propagate the uncertainty of $M_A$. Include survey, shape, clock, angular averaging and higher-order errors separately.

## Two reserved light readings with no fitted uniform term

For a prompt radial echo from A to B and back let E be the change of elapsed time at A. Let B's ring record the change C in azimuth of the direct outward ray launched at **45 degrees** to the radial direction at A. The oblique angle keeps the integral regular. Set $p=R/\sqrt2$, $w=1-p^2/r^2$. Differentiating the path integrals at fixed launch angle gives

$$
 E=2\int_R^{2R}[n(R)-n(r)-f_1(r)/2]\,dr,\qquad
 C=\int_R^{2R}\frac{p}{r^2\sqrt w}
 \left[\frac{n(r)-n(R)}{w}-\frac{f_1(r)}2\right]dr .
$$

The second uses the local impact ratio $pN(r)/N(R)$ inside the ray integral. Substituting the exact branch and integrating with $x=p/r$ gives

$$
 E_*=(4\log2-2)M_A+\tfrac{11}3\lambda R^3,\quad
 C_*=\left(\frac{13}{2\sqrt7}-2\right)\frac{M_A}R
 +\frac{1-1/\sqrt7}{4}\lambda R^2 .
$$

Write $q=3(1-1/\sqrt7)/44$, $c=13/(2\sqrt7)-2-q(4\log2-2)$. **The joint prediction is $C-qE/R=cM_A/R$**, with $c\simeq0.424$. This tests a combination. Check both readings separately with an independent spatial turn for $\lambda$ to exclude cancelling errors. For finite $\Delta$ the joint absolute error is bounded by

$$
 \frac{\Delta}{R}\left[
 1-1/\sqrt7+\tfrac\pi4-\arcsin(1/\sqrt8)+q(4-2\log2)\right].
$$

Indeed in C use the maximum clock error $\Delta/R$ and $|f_1-f_*|/2\le\Delta/R$. The kernels integrate to $1-1/\sqrt7$ and the reference sweep. In E integrate the varying clock and spatial bounds directly.

## What would make this a source prediction?

For a compact change inside $b-d$, the independently calibrated matter contrast $\hbar S=2\pi L\,\mathcal E$ and balance $S=\eta D_A$ would give $M_A=\mathcal E/(4\eta\hbar)$ with no fitted pull. See the [finite algebra](../../../experiments/tidal_shape/Displaced.lean). In the proposed chart the two deposits are at radius $\sqrt{147}$. With $d=\sqrt3$, radius **14** encloses them for every shift. The three fixed radius-13 groups in the signed experiment do **not** establish this coverage under rotation.

Both signs matter. Beyond the collar choose a smooth positive bump in k returning to the same endpoint with $U=0$, so V changes sign. Alternatively keep k constant and use a negative bump in U with $V=-U$. Integrating the displayed equations for z and n preserves the collar contrast and endpoint but changes intermediate release readings. A uniform change of z on the collar cancels from the contrast.

**Status.** The archive measures jobs. It lacks an energy calibration, physical balls and area response, the optical signs and outer reading, registered free probes and identified direct rays on the same source. The [one-launch entropy](APERTURE.md) fails the required contrast. This theorem reduces what must be shown for the directional mean. It gives no individual sky map or nonlinear result.


## A consequence for the measured 1852 comparison

Compare the blank addition and the single private unit at 1852 in the [three-grant experiment](THIRD_GRANT.md#why-three-is-the-minimum-here). Through **two** matched exterior grants every exterior book agrees, even given the entire collection of these books. This has a consequence independent of any particular clock formula. A common instrument using just those observations has the same output distribution in the two cases. Include the initial exterior history and any common randomization. No estimator can recover the hidden choice with better than half success on equal prior odds.

Suppose the outer shape comparison could be read from that information alone with a common registration. Give its inferred change zero an error bound $\xi_k$ in k units. Include instrument resolution, conversion of the finite intervention to a slope, angular coverage and calibration in that bound. Suppose also that the independent source balance has error $|M_A-\mathcal E/(4\eta\hbar)|\le\xi_M$. The optical signs would require

$
 \frac{\mathcal E}{4\eta\hbar} \le \xi_M+\xi_k/3 .
$

This uses only the **inequality** $3M_A\le k(T)$, even without saturation. A positive, resolved source cannot satisfy all these hypotheses with that restricted reader. The proof does not assign zero tidal response to unmeasured shapes. No bound on $\xi_k$ is established for such a shape instrument here. At the third grant 809 and 720 can distinguish the inputs. Their receipts by themselves establish no shape reading.

For imperfect sign information let $w=3P/(Lr^4)$ and $B(r)=\int_{b-d}^r w(s)\,ds$. The exact discrepancy, by changing the order of integration, is

$
 \Delta=\int_{b-d}^T \left[B(r)(U+V)+r w(r) U\right]\,dr .
$

Thus a lower bound $-\sigma$ on just this signed integral suffices for the exclusion test, replacing $\xi_k$ by $\xi_k+\sigma$. The release and path error bounds above use the stronger signs throughout. A bound inferred from the very endpoint being tested would be circular.

Run **python3 -IBS mean_field.py** here for analytic controls and numerical quadrature of synthetic comparisons.
