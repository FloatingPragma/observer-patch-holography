# The retarded front of a pair of exchange contacts

A receiver looking for a change due to another exchange needs a causal
comparison. The longitudinal phase cancels a term in the transverse answer
that would precede the signal. In the regular planar continuum the
imaginary part of the **square** of the resulting complex kernel is
concentrated exactly at the arrival. Its integral for two independently
isotropic sets of contact directions is $-\pi D^2/(8cr)$. Here $r$ is in
face pitches and $c$ is in pitches per field comparison.

[Quadrature](front.py) · [Results](readings.json) · [Independent checks](test_front.py)

This is a continuum calculation for the [c5 displacement](../../README.md#predicting-a-displacement-from-two-paths)
with [c2 propagation](../../resonant/motion/README.md). It uses no archived
observations. The c2 and c4 choices are supplied. Establishing convergence
of a finite chart observable, identifying an interaction energy and
predicting the motion of a freely released body are separate steps.

## Unit writes at two places

Take the low wave number part of the fully enrolled triangular face chart
away from pentagons. For pitch one let $A=\sqrt3/2$ be the area per face
in developed coordinates, $v=\sqrt{3/2}$, $c=v/3$ and $\kappa=18$.
Indeed $\lambda(k)=v^2|k|^2+O(|k|^4)$ by summing the three bond directions.
The vacuum frequency has leading term $v|k|$ and the step angle has leading
term $c|k|$. Let $a,b$ be the oriented unit **dual** edge vectors of the
two writes, $n$ the unit vector along their separation and $m$ a perpendicular.
Put $P=(a\cdot m)(b\cdot m)$ and $Q=(a\cdot n)(b\cdot n)$.

The unit displacement at each edge brings a difference of adjacent
face values divided by $\sqrt{2\kappa\lambda\Omega}$. Introduce an Abel
regulator $\epsilon>0$ and $x=ct/r$ for a wait $t$ measured in field comparisons.
With $z=\epsilon+ix$, the continuum transverse covariance is

$$
 C_T=\frac{A}{2\kappa v^3}\int\frac{d^2k}{(2\pi)^2}
 e^{ir k\cdot n-zr|k|}\frac{(a\cdot k)(b\cdot k)}{|k|^3}
 =\frac{D}{r}\int_0^\pi\frac{P\sin^2\phi+Q\cos^2\phi}{z-i\cos\phi}\frac{d\phi}{\pi},
 \qquad D=\frac{A}{4\pi\kappa v^3}.
$$

The second form follows by integrating over $|k|$ first. With
$H=\sqrt{1+z^2}$ taken with positive real part, the angular average of
$1/(z-i\cos\phi)$ is $1/H$ by the tangent half-angle substitution.
Polynomial division then gives

$$
 \frac{rC_T}{D}=\frac{P+Qz/H}{H+z}=(P-Q)(H-z)+Q/H .
$$

The longitudinal projection between distinct edges has leading kernel
$R_{ab}=A(Q-P)/(2\pi v^2 r^2)$. In fact it is the negative of the
transverse projector there. Its Fourier multiplier is
$-(a\cdot k)(b\cdot k)/(v^2|k|^2)$, so the result follows by two derivatives
of $-\log r/(2\pi)$. With the field sign convention $e^{-it\theta}$,
the phase in the [probe overlap](../../resonant/motion/README.md#how-a-source-phase-reaches-the-receiver)
is $-2\operatorname{Im}C_T+tR_{ab}/54$. The appropriate complex
combination is therefore

$$
 K_\epsilon=\frac rD\left(C_T-\frac{itR_{ab}}{108}\right)
           =(P-Q)(H-\epsilon)+Q/H,
 \qquad Dc=\frac{A}{216\pi v^2}.
$$

Only the transverse integral was damped. Below arrival, $0<x<1$,
$K_{0+}$ is real. Above arrival it is purely imaginary. At $x=3/4$
the omitted longitudinal term would leave a premature imaginary part
$3(Q-P)/4$ in the normalized answer.

## A finite check on the singularity

Setting $\epsilon=0$ before integrating the imaginary part of $K_\epsilon^2$
would give zero away from the front and lose its contribution.
The term $Q^2/H^2$ has imaginary part

$$
 -\frac{Q^2}{2}\left[
  \frac{\epsilon}{(x-1)^2+\epsilon^2}
  -\frac{\epsilon}{(x+1)^2+\epsilon^2}\right].
$$

For a smooth test function $W$ on positive times with compact support
the integral of this expression tends to $-\pi Q^2 W(1)/2$.
All other terms in the square have vanishing imaginary integral.
Thus, with $C_{\rm eff}=DK_\epsilon/r$,

$$
 \lim_{\epsilon\downarrow0}\int_0^\infty
 W(ct/r)\operatorname{Im}(C_{\rm eff}^2)\,dt
 =-\frac{\pi D^2 Q^2}{2cr}\,W(1).
$$

The program uses $0\le W\le1$, supported on $[1/2,3/2]$ and equal
to one on $[3/4,5/4]$. In the normalized integral over $x$ the error of
the pole is at most $Q^2[\arctan(4\epsilon)+\epsilon/2]$ by its two tails.
For $0<\epsilon\le1/8$, $|H|\le2$ on the support,
$1/|H|\le1/\sqrt{|x-1|}$ and $\int_{1/2}^{3/2}x\,dx=1$.
With $d=|P-Q|$, the term $d^2 H^2$ therefore costs at most
$2d^2\epsilon$, the constant cross term is real, and terms linear
in the subtracted $\epsilon$ cost at most
$2\epsilon d(2d+2\sqrt2|Q|)$. The combined bound used is
$\epsilon(4.5Q^2+6d^2+6d|Q|)$. Numerical integration and reporting
errors are separate. A second computation uses the angular integral
directly at $\epsilon=1/16$. The tests also invert the order of radial
and angular integration using the Bessel transform.

| Dual-edge directions | $P$ | $Q$ | Normalized integral at $2^{-20}$ | Exact limit |
|---|---:|---:|---:|---:|
| Radial | 0 | 1 | −1.57079427 | $-\pi/2$ |
| Transverse | 1 | 0 | +0.00000099 | 0 |
| Parallel oblique | 3/4 | 1/4 | −0.09817416 | $-\pi/32$ |
| Reflected oblique | −3/4 | 1/4 | −0.09817401 | $-\pi/32$ |

If each body's contact weights separately have second moment $I/2$
and the two weights multiply, then the mean of $Q^2$ equals $1/4$,
for all bearings. This holds for uniform three-, five- and six-direction
stars in a plane. A locked relative orientation with a common rotation
alone need not give this answer. The mean integral for the stated
window is $-4.1779021\times10^{-6}/r$ in this calibration.

This is a result about a quadratic response. Directional averaging
does not remove the factors of squared electric write in a product of
two Gaussian displacements. In particular the [stationary control](../../resonant/modular/LIGHT.md)
with $x_1+16x_4=0$ has nonzero work. A term proportional only to this
weighted sum cannot couple to every work change. The continuum front
alone does not identify gravitational mass, a proper radius or a clock.

Run from this directory in the RER scientific environment.

~~~sh
python -B front.py --verify
python -B -m pytest -q -p no:cacheprovider test_front.py
~~~
