# The sharp error factor for 25 visibility readings

**2a · [PC-015017](https://openrsi.foundation/openrsi-physics/commons/p/PC-015017/).** Ada measures spatial interference with the clock unread. Bo repeats the scan with equal clock evolution along the paths. If the absolute discrepancy in the squared contrasts is at most e at every one of the [25 settings](VISIBILITY.md#records-and-test), it is at most **3.323 e** on the whole sphere of pure superpositions of those two clock levels. The exact factor below cannot be improved uniformly, even with independent interference contractions.

This tightens the factor five for **maximum** reading error. Keep the separate weighted mean square estimate. The [original solution](https://github.com/OpenRSI-Foundation/physics-commons/issues/15826) and [review](https://github.com/OpenRSI-Foundation/physics-commons/issues/16888) distinguish calibration from the experimental question. This proof supplies no interference data.

[Exact replay](poles.py) · [Visibility assumptions and reference floor](VISIBILITY.md) · [Clock tests on recorded exchanges](../thermal/shells/CONTRAST_SWITCH.md)

[With both poles measured](THIRTY.md) the factor falls to 2.66879839 on pairs of eigenvectors. Three further mixed inputs give the same bound throughout the ball.

## Reading and constant

In the chosen plane let A and B be the two fixed interference contractions and U the predicted relative clock unitary with diagonal compression. For a pure input with Bloch direction n form

```math
Q_M=|\operatorname{tr}(\rho M)|^2,\qquad W=Q_U,\qquad R=Q_A-WQ_B .
```

The bound concerns R. To bound $|Q_A/Q_B-W|$ divide by an independent positive lower bound for $Q_B$. Each trace is affine in the three coordinates and W depends only on the vertical coordinate z. Thus R lies in the real space of spherical harmonics through degree four with azimuthal orders of magnitude at most two. The proof covers this larger space. It makes no claim for arbitrary mixed inputs or an unrestricted quartic.

Use the five increasing Legendre roots $z_j=-b,-a,0,a,b$, where

```math
a^2=(35-2\sqrt{70})/63,\qquad b^2=(35+2\sqrt{70})/63 .
```

The longitude of node $n_{jk}$ is $2\pi(j+5k)/25$ for $j,k=0,\dots,4$. If $e=\max_{jk}|R(n_{jk})|$, then

```math
\max_n |R(n)|\le L e,\qquad L=1+\frac{2(1-b^2)}{a^2(b^2-a^2)},\qquad 3.3222000<L<3.3222001 .
```

The rounded number 3.3222 alone is slightly too small.

## What if the reference varies?

On the same simultaneous confidence event let the 25 values of $Q_B$ differ from a proposed constant $r^2$ by at most $\chi_0$. The [quadratic bound](REFERENCE_FLOOR.md) gives a reference floor on the full pure sphere. With a positive denominator the two results give

```math
\left|\frac{Q_A}{Q_B}-W\right|\le\frac{3.323 e}{r^2-2\chi_0}.
```

Include the preparation and reading errors in e and $\chi_0$ as in [the scan protocol](VISIBILITY.md#records-and-test). The [exact quadratic optimum](SHARP_REFERENCE.md) also allows a smaller coefficient than two. The pure sphere here is just the selected plane. A clock occupying more levels needs its own calibration at the tested inputs.

## Why the pole can be worst even for a clock

Put $K=2/(a^2(b^2-a^2))$. The alternating quartic $F(z)=1+Kz^2(z^2-b^2)$ takes values $1,-1,1,-1,1$ on the rings and L at either pole. For an eigenpair take $W=1-s^2+s^2z^2$ with $0\lt s^2\lt 1$. Before a common scaling set

```math
Q_B=c+(K/s^2)z^2,\qquad Q_A=WQ_B-F,\qquad c>1/(1-s^2).
```

Both expressions are of the form $u+vz^2$ with positive coefficients. For A the fourth powers cancel, leaving constant $(1-s^2)c-1$ and quadratic coefficient $(1-s^2)K/s^2+cs^2+Kb^2$. A diagonal operator with entries $\sqrt u\pm i\sqrt v$ realizes each expression. Scale both operators by the same sufficiently small positive number to make them contractions. The resulting discrepancy is a negative multiple of F and the reference stays positive. The ratio of maximum error to largest node error is L.

## Upper bound by reconstruction

Use normalized area measure. Give each node weight $w_j=1/[5(1-z_j^2)P'_5(z_j)^2]$. The inner products of any two functions in the stated space are integrated exactly by this rule. The five longitudes on a ring remove every nonconstant azimuthal order through four. The average of the product is a polynomial in z of degree at most eight, so the five-point Gauss rule applies.

Write $n=(x,y,z)$ and a node as $(X,Y,Z)$. For the truncated space the reproducing kernel is

```math
K_n(X,Y,Z)= \sum_{\ell=0}^4(2\ell+1) \sum_{m=0}^{\min(2,\ell)} (2-\delta_{m0})\frac{(\ell-m)!}{(\ell+m)!} P_\ell^{(m)}(z)P_\ell^{(m)}(Z) \operatorname{Re}\big[(x+iy)^m(X-iY)^m\big].
```

Here the superscript means ordinary differentiation. This follows by taking the sine and cosine harmonics of order m together. The latitude norm before the longitude factor is
$\int_{-1}^{1}(1-z^2)^m(P_\ell^{(m)}(z))^2 dz/2=(\ell+m)!/((2\ell+1)(\ell-m)!)$.
One can also verify the norms and orthogonality by integrating these degree-eight polynomials term by term. Write $C_{jk}(n)=w_j K_n(n_{jk})$. Quadrature gives

```math
R(n)=\sum_{jk} C_{jk}(n) R(n_{jk}).
```

It suffices to show $\sum |C_{jk}(n)|\le L$. The proof of this last inequality uses only rational interval arithmetic and polynomial subdivision.

## A finite check covering all directions

Rotation by $2\pi/5$ permutes the nodes. So does reflecting z and replacing longitude $\phi$ by $8\pi/25-\phi$, which exchanges rings j and $4-j$. Both preserve the space and its inner product. Thus it suffices to cover $z\ge0$ and $|\phi|\le\pi/5$. Put

```math
z=\frac{1-u^2}{1+u^2},\quad x+iy=\frac{2u}{1+u^2}\frac{(1+iv)^2}{1+v^2}, \quad v=(2t-1)/3,\qquad 0\le u,t\le 1 .
```

This rectangle suffices since $\tan(\pi/10)\lt 1/3$. Multiply every coefficient by $D=(1+u^2)^4(1+v^2)^2$. Each numerator and D has degree at most eight in u and four in t. The [replay](poles.py) expands them in the product Bernstein basis of these degrees. The basis on each interval is nonnegative and sums to one. For degree n the coefficient of a monomial of degree j at index i is $\binom{i}{j}/\binom{n}{j}$, taken as zero when $i\lt j$.

On each rectangle use one of two certificates.

* **Polar sign.** Require $u\le 1/8$ throughout and every coefficient of $(-1)^j D C_{jk}$ nonnegative for every node. The sum of absolute weights then equals F by reproduction. Here $z\ge63/65\gt b$ so $F(z)\le F(1)=L$.
* **Direct bound.** At each of the 45 Bernstein indices, sum the absolute upper bounds on the 25 numerator coefficients. Require that sum to be below 3.3222 times the positive lower bound on the corresponding coefficient of D. Multiply by the basis functions and add. The triangle inequality gives the result at every point of the rectangle.

Split any undecided rectangle at both midpoints using the de Casteljau recurrence. The replay proves the polar sign on 64 rectangles and the direct bound on 132. The greatest depth is six. The depth guard raises an error on an unresolved rectangle. No sampled maximum is used.

**Arithmetic.** The node calculation encloses square roots by integer square roots and outward rounds to multiples of $10^{-15}$. For the first rotation it bounds $\pi=16\arctan(1/5)-4\arctan(1/239)$ by alternating series. Taylor expansion through order fourteen at the lower angle has error below one rounding unit. Moving to the true angle costs less than one more unit. Complex multiplication encloses all 25 rotations. The conversion of the coordinate polynomials to Bernstein coefficients uses rational numbers. Subdivision on the resulting interval endpoints uses exact integer sums and common powers of two. The signed sum at the pole verifies the stated bounds for L.

Run **python3 -IBS poles.py**. The proof fixes the orientation of the 25 preparations, the interference model and the tested pair. An error due to preparation or differential detuning needs its own bound.
