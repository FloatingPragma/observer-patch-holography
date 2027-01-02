# Three turns can determine a whole band

**OW-26 and OW-27 · 2b · Conditional theorem.** Three stationary observers can test whether a free probe between them will have an inverse-square acceleration plus a term proportional to radius. They need three spatial comparisons and a single transfer between the ends. No probe acceleration is used to set the strength. A [separate source experiment](DISPLACED.md) tests what fixes that strength. No observer on the reference law has yet reported this set of calibrated measurements.

## Which readings?

On the [static spherical branch](BAND.md) place observers A, C and B at independently surveyed areal radii $R_A<R_C<R_B$. Use light speed one. A marker uses proper radial interval $ds$ and $F=dR/ds>0$. Each station measures $1-F$ in [turns around its ring](../cut_variance/nested_sources/annular_balance/motion_and_light/RINGS.md). Check spatial transport, unwrapping, the frames of carriers and the radial survey independently.

Let $N_B/N_A$ denote the ratio of B's reception interval to A's emission interval for two pulses on one stationary path. Use matched clock units and calibrated or cancelling delays. Alternatively use one identified direct nonradial ray. The same ratio is $R_B\sin\theta_B/(R_A\sin\theta_A)$ from conserved angular momentum and energy in the static account. Angles are relative to the local radial direction. One can reserve the other measurement. The normalization of N is arbitrary.

The two tests are

1. $N_B/N_A=F_B/F_A$.
2. Plot the three points $x=R^{-3}$ and $y=(1-F^2)/R^2$. The middle point lies on the chord through the ends.

Assume a smooth static spherical comparison on the entire band. Require **null convergence** for the radial and tangential directions throughout it. In [the optical convention](BAND.md#how-the-span-fixes-the-missing-scalar) these say $H\le0$ and $e\le0$ for the half radial trace and full tangential trace. The signs need independent support, for instance from the corresponding projected balances and nonnegative null stress. No vacuum, local density profile, vanishing traces, field equation or prescribed value of the cosmological term is assumed for this implication.

## Why the tests work

Write $d\xi=ds/R$, $A_N=d\log N/d\xi$, $P=F-A_N$, $j=1-FP$ and $f=F^2$. Define
$$
 w=\frac{NF_A}{N_AF},\qquad q=Rj,\qquad k=wq.
$$
The identities in BAND, with primes here denoting derivatives in R, give
$$
 \frac{w'}w=-\frac{H}{Rf},\quad q'=-e-HP/F,\quad
 k'=w(-e-H/f),\quad Rf'=2(f-1+j+H).
$$
In particular w and k are nondecreasing. Test 1 forces w to be one throughout, hence $H=0$. Then
$$
 \frac{dy}{dx}=\frac23 Rj,\qquad \frac{d^2y}{dx^2}=\frac{2R^4}{9}e\le0.
$$
A concave function touching the chord at an interior point is affine over the full interval. Indeed a strictly higher point on either side would force the interior value higher by interpolation with the opposite end. Thus Test 2 forces $e=0$. The slope is $2M$, the intercept $\lambda$, so
$$
 f=1-2M/R-\lambda R^2,\qquad N/N_A=F/F_A,\qquad Rj=3M.
$$
A second route needs no middle ring. Obtain both j values independently by [tangential visitors](VISITOR.md). The **one** equality $k_B=k_A$ suffices since both terms of $k'$ have the same sign. This route does not require a measured nonzero j.

## What remains to be predicted

At any withheld radius, a probe released from rest records initial **inward** acceleration in areal radius on its own proper clock
$$
 a_R=-d^2R/d\tau^2=F A_N/R=(f-1+j)/R=M/R^2-\lambda R .
$$
For any two other stations the predicted pulse ratio is $\sqrt{f_2/f_1}$ and the sine ratio is this times $R_1/R_2$. A bending test should compare the same ray with a flat prediction between surveyed directions. For a direct outward segment of impact parameter $b=R_1\sin\theta_1/F_1$, the predicted azimuthal sweep is
$$
 \Delta\phi=\int_{R_1}^{R_2}\frac{b\,dR}{R^2\sqrt{1-b^2 f/R^2}} .
$$
This follows in the normalization $N=F$ from the null condition. Require no intervening turning point. Use independent source, motion, bearing and clock controls. Relayed copies alone need not trace this ray.

## Finite errors at C

Keep every compatible set of readings. For each, require $1\le w\le W=w_B$ and put $Z=(1-w^2 f)/R^2$. The endpoint values of Z are measured. At C use $1\le w_C\le W$. Direct differentiation, without setting H to zero, gives
$$
 \tfrac32 Z_x=wk-R(w^2-1).
$$
For increasing x on each of $[x_B,x_C]$ and $[x_C,x_A]$, enclose the w-weighted mean of k by dividing
$$
 \tfrac32\Delta Z+[0,(W^2-1)\tfrac32\Delta(x^{2/3})]
 \quad\text{by}\quad [\Delta x,W\Delta x].
$$
Use interval division including both denominator endpoints. Since k decreases weakly with x, the **lower** end for CA and **upper** end for BC bracket $k_C$. Reversed bounds reject the comparison. Insert $j_C=k_C/(w_CR_C)$ in the release formula. This needs no interior derivative bound. A finite error bar does not imply exact rigidity. The [rational check](displaced.py) includes the measurement uncertainty of f with exact example radii.

## What can defeat the inference?

* Drop the transfer. With $F=1$, $t=\log(R/R_A)$ and $N=\exp(pt)$ for positive p, all three turns vanish, $H=-p$, $e=-p^2$ and the release is $p/R$.
* Drop the radial sign. With $F=1$, $L=\log(R_B/R_A)$ and $N=1-ct(L-t)>0$ for sufficiently small positive c, both tests pass and $e=-2c/N<0$. The radial sign changes and the release need not vanish.
* Drop the middle turn. With $N=F$, add $\epsilon(x-x_B)(x_A-x)$ to an affine y. Both endpoint readings stay the same and $e<0$ for small positive $\epsilon$.
* Drop the tangential sign. Instead add $\epsilon(x-x_B)(x-x_C)(x-x_A)$. Both tests pass but e changes sign and the release at C changes.

In the last two cases keep f positive. The examples are competing effective descriptions, with no claim that the reference dynamics generate them.
