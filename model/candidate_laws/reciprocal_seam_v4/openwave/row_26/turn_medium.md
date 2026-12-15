# How many pitches separate a bend from local refraction?

**Four distinct pitches suffice when both local wave coefficients can vary independently.** In the stated class three cannot recover even the inward coefficient at the two test radii. The proof allows a different local gap and a different transfer at every ring. Transferring the rulers and clocks remains a separate problem.

[Measured local settings and synthetic controls](turn_medium.json) · [Calculation](turn_medium.py) · [Independent derivative and checks](test_turn_medium.py) · [Common dispersion test](turn_slope.md) · [Earlier integrated angles](bearing_drift.md)

## 2a · Four pitches and an independent fifth

Use the [opposite phase preparations](turn_pitch.md) at pitches .2, 1, 2.4 and 3, with 1.7 held aside. These are simulated repeats on the charged Level 4 guide 1207 through 1237, seed 2026120113, release `20261203-electric-seams-v1`, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. The two electric preparations are separate. Retain every miss. On fresh launches at two continuing counts including waits, the central pair and the next pair give the two fringes X,Y. Use atan2(5Y−1,5X−1) for the signed pitch. The three central returns give \(\cos^2\omega\) as in the two-pitch test. Use the positive branch below π/2 at the selected settings. Four counts check the doubled angle. Changes in occupancy at 1239 from one to two counts give the signed current.

At all ten settings the independent readings on both phase branches give
\[
 \cos\omega=c_0-p(1-\cos k),\qquad v=p\sin k/\sin\omega ,
\]
where \(c_0\) comes from a separate zero-pitch return and p from a sharp launch. The two \((c_0,p)\) pairs are (.99968730,.49996645) and (.99718722,.49969808). This checks a local wave calibration. The test below needs the [momentum origin](pitch_origin.md) and a common isotropic propagation law on the shells.

## 2b · Local change of the wave law

At one tangency on [the shared geometry](turn_slope.md), write \(f=\sqrt F\), ℓ for proper length per cell, τ for proper time per local sweep. For signed branches with angular momentum \(j=\pm rk/\ell\), take Hamiltonian \(U\pm (N/\tau)\omega\). For fixed j and zero radial momentum the derivative of k with respect to r is \(k(\partial_r\log\ell-1/r)\). Average the two bearing slopes to cancel the common U gradient. Differentiation of the Hamiltonian gives
\[
 L(k)=-A+\alpha(k)B+\frac{C+(1-\cos k)P}{k\sin k},
 \qquad\alpha(k)=\frac{\omega\sin\omega}{p k\sin k},
\]
\[
 A=f(1-r\partial_r\log\ell),\qquad B=rf\partial_r\log(N/\tau),
 \qquad C=-rf\,\partial_r c_0/p,\qquad P=rf\,\partial_r p/p .
\]
These are local relations, even on a changing spherical chart. At each matched event invert the four means with that event's calibrated \(p,c_0\). Predict the fifth. The extra terms allow **both** independent spatial changes. Each setting needs matched positive and negative branch launches.

With uniform proper units \(A=f,\ B=rf\,\partial_r\log N\). Thus \(D_{\rm full}=rAB\) and \(F=A^2\), which supply both inputs to the [fixed-volume and release test](turn_slope.md). For varying units only A and B follow from these measurements. See the [separate clock comparison](../row_27/turn_clock.md).

## Why four are sufficient and three miss the pull

Take \(0<k<\pi,\ x=\cos k,\ y=c_0-p+px,\ u(x)=\arccos(x)\sqrt{1-x^2}\). Use \(.99<c_0<1,\ .49<p<.51\), including both measured guides. Multiplication by \(k\sin k\) turns a difference giving identical readings into
\[
 -\Delta A\,u(x)+(\Delta B/p)\,u(y)+\Delta C+(1-x)\Delta P=0.
\]
The following proof is for these continuous coefficients at fixed \(p,c_0\). It assumes that both gradients may vary independently.

Put \(H=-u''\). The change \(s=\tanh(t/2)\) in \(\int_0^\infty dt/(x+\cosh t)\) gives \(\arccos x/\sqrt{1-x^2}\). Differentiate \(u'=-1-x\arccos x/\sqrt{1-x^2}\) to obtain
\[
 H(x)=\int_0^\infty\frac{\cosh t}{(x+\cosh t)^2}\,dt>0 .
\]
Differentiation under the integral holds on each compact interior interval. H decreases and is log convex by Hölder's inequality applied to the positive log convex integrands. Hence \(R=-H'/H\) is positive and decreasing.

Then \(J(x)=pH(y)/H(x)\) increases strictly and \(0<J<.52\). Indeed its logarithmic derivative is \(R(x)-pR(y)>0\) for \(y\ge x\). For \(y<x\), \((x+\cosh t)/(y+\cosh t)\le (1+x)/(1+y)\le 2/(1+c_0)\). Therefore \(R(y)/R(x)\le[2/(1+c_0)]^3\) by bounding the derivative integrand and using \(H(y)\ge H(x)\). This gives the same strict sign. The squared bound on the original integrals gives \(J\le p[2/(1+c_0)]^2<.52\).

Four distinct roots force two distinct roots of the second derivative by Rolle's theorem. That requires \(\Delta A=J(x)\Delta B\) at two different x, hence both changes vanish and then the affine terms vanish. With **three** readings there is a nonzero kernel. At one intermediate x the same derivative argument gives \(\Delta A=J(x)\Delta B\) with \(\Delta B\ne0\). In uniform units on the de Sitter reference the differential of \(rAB\) along this line is
\[
 rq\,\Delta B\left(1-\frac{r^2}{q^2}J(x)\right)\ne0
 \quad(1/4\le r\le1/2).
\]
Small changes in the four independent inputs can therefore keep all three slopes fixed while changing the inferred pull. The [fixed exchange relation](../row_23/guide_price.md) reduces this count to three in the registered guide family. For the release coefficient alone, [two tuned settings](turn_pair.md) suffice under that restriction.

## Precision and controls

On the two measured settings, the fourth slope changes by 2.339 per unit hidden A variation chosen to keep the first three constant. The fifth changes by about −.0623. These are control predictions. No angular readings are in the guide data.

* At fixed calibration, error ε per mean costs less than \(3.75\epsilon\) on A and \(22.67\epsilon\) on B. The fifth prediction costs less than \(1.08\epsilon\) before its own measurement error. The tests differentiate the local energy at fixed angular momentum independently, varying both coefficients, both units and the common phase gradient.
* For absolute probability errors \(10^{-9}\) at the calibration centres, allow \(8\times10^{-9}\) on each k from the two fringes, \(5\times10^{-9}\) on \(c_0\) and \(10^{-9}\) on p. On these five settings \(k\sin k>.039,\ y>0,\ |u'(y)|\le2\). The denominator changes by less than \(3.4\times10^{-8}\). Applying these bounds to the displayed row gives a row-sum error under .00015. With nominal inverse maximum row sum below 35, the inverse perturbation factor is below \(1/(1-.00525)\). For a recovered four-vector z using the nominal matrix, a conservative absolute error bound in maximum norm is \(35(\epsilon+.00015\|z\|_\infty)/(1-.00525)\). Include angular sampling, arc size, calibration transfer and derivative errors separately.

The numerical gains describe this choice of well separated pitches. Near coincidence the inference can be arbitrarily ill conditioned. Applying it to physical rays also needs the geometric optics limit, short enough wavelengths relative to gradients, and identification of the same physical region across measurements.
