# What a short return on one rim measures

**The first three coefficients of a return-time distribution separate areal radius, optical gradient and optical curvature.** Repeating the gradient at nearby radii gives the radial ruler on a static branch. Time symmetry at one instant alone is insufficient.

[Independent null rays](test_rim_series.py) · [Application](rim_echo.md) · [Population and order comparison](order_area.md)

## One clock and a random respondent

A home at rest on a spherical rim selects a respondent uniformly in solid angle on that same rim. Record half the direct round trip on the home's proper clock. Require reciprocal light propagation, prompt return or a calibrated delay correction, and coverage independent of direction. Account for misses before constructing the cumulative probability F. A uniform list of names requires a separate check of its angular measure.

Use a smooth static spherical geometry with optical range a,
\[
 ds^2=N^2(-dT^2+da^2+f(a)^2d\Omega^2),\qquad
 R=N f,\qquad d\ell=N\,da .
\]
Take the local shortest branch, with no remote shortcuts at small times. If the full angular separation at threshold τ is θ, then \(F(\tau)=\sin^2(\theta/2)\). A one-way optical length is \(s=\tau/N\) at that rim. Write \(p=f'^2,\ H=f f''\) with primes in a. Then
\[
 F(\tau)={\tau^2\over4R^2}
   +{p-1\over48R^4}\tau^4
   +\underbrace{{4p^2-5p+1-3pH\over1440R^6}}_{c_6}\tau^6
   +O(\tau^8).
\]

## Derivation

Let \(z=s/2\). By reflection symmetry the optical geodesic is tangent to a sphere at its midpoint \(a_*\). Angular momentum in unit optical speed is \(f_*=f(a_*)\), so the radial equation is \(\ddot a=f_*^2 f'/f^3\). Put \(k=f'/f,\ h=f''/f\). Taylor expansion from the midpoint gives
\[
 a=a_*+k_* z^2/2+k_*(h_*-3k_*^2)z^4/24+O(z^6).
\]
Using \(k'=h-k^2\) to solve backwards gives
\(a_*=a-kz^2/2+k(5h-3k^2)z^4/24+O(z^6)\).
The endpoint derivative of length with respect to angle is the conserved angular momentum. Thus
\[
 {d(\theta/2)\over dz}={1\over f_*}
 ={1\over f}\left(1+{k^2 z^2\over2}
 +{k^2(9k^2-8h)z^4\over24}\right)+O(z^6).
\]
Integrate, then take the squared sine. In flat space p=1 and H=0, so only the first term survives. For unit de Sitter \(q=\sqrt{1-R^2}\), \(N=q,\ f=\sinh a,\ p=q^{-2},\ H=p-1\). The exact local answer \(\sinh^2(s/2)/f^2\) gives \(c_6=1/(1440R^2 q^4)\).

On a regular branch with \(u=dR/d\ell>0\), \(R u\,dp/dR=2 f'H\). Thus
\[
 u={2f'(4p^2-5p+1-1440R^6c_6)\over3R p\, dp/dR}.
\]
This uses the sign of f′, positive near the de Sitter blank, and requires \(p\,dp/dR\ne0\). It gives no such inverse at a flat blank. Compare the radii in common clock units. Fit the leading and fourth coefficients to sufficient precision before using the tiny sixth term. No finite accuracy follows from a formal series alone.

## Control with a stationary instant

Multiply only the radial metric coefficient by \((1+t c(a)T^2)^2\). At T=0 the entire spatial metric and its first time derivative agree with the blank. The areal labels and the clocks of fixed respondents agree at all times. Compare echoes centred at T=0, with reflection at that instant. Time symmetry supplies the reverse segment.

At fixed endpoints the first change of optical travel time on the returning leg is
\[
 \delta s=\int_0^s c(a(T))T^2\dot a^2\,dT
          ={c k^2 s^5\over30}+O(s^7).
\]
Indeed the variation of path in the blank length vanishes by the geodesic equation. On that path \(\dot a=k(T-s/2)+O(s^3)\) and \(a(T)=a+O(s^2)\). At fixed clock threshold this **subtracts** \(\delta s\,dF/ds\) from F, giving
\[
 \delta(1440R^6c_6)=-24c\,p f^2 .
\]
The fourth coefficient is unchanged. Applying the static inverse at the de Sitter blank would report \(8cq\) for the change of u when it is actually zero.

The check shoots null rays between equal-radius endpoints, including the temporal connection terms. It extrapolates the coefficients from five short spans for four optical profiles and three radial time dependences. These are instrument controls. A calibrated light cone, respondents and timing response on the actual source remain experimental inputs.
