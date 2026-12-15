# When do landing angles fix the entire release profile?

**If the departure from inverse square changes sign at most k times,
\(k+1\) distinct launches suffice with exact readings.** Without this
restriction an accumulating family can still determine the profile,
but a finite list can miss a smooth departure entirely.

[One launch and its volume correction](band_optics.md) ·
[Two-angle comparisons](radial_beam.md)

## 2b · What Inner and Outer compare

Keep the [band assumptions](band_optics.md) on one static source,
one pair of independently surveyed areal radii \(0<u<v<1\), and the
same metric for light and released probes. For each fixed outward
launch sine \(0<s<1\), record the sweep to the landing on the outer
rim. Put \(q^2=1-r^2,\ b=us/q_u,\ c^2=1-b^2q^2/r^2\).
Use the band weights \(G(r)=\int_r^v dx/(x^2 c(x)^3)\) and
\(g=G/(r^2q^2)\) at **that** launch. Test a common independently
specified M, for example \(E/(4\eta)\) with a calibrated source and
strength. The observable residual is
\[
 R(s^2)=\frac{\delta\Phi}{b}
 +\int_u^v\left(\frac{2G}{q^4}-\frac{1}{r^3q^2 c}\right)m\,dr
 - M\int_u^v g\,dr .
\]
The spatial term needs the measured profile \(m=-r\delta F/2\) or
just its indicated proper-volume moment per launch. Substituting M
for m would require a separate proof.

For \(D=-r^2\delta(d^2r/d\tau^2)\) on the probe's proper clock,
the band identity gives \(R=\int g(D-M)\,dr\). Exchange the two
integrations and write
\[
 H(r)=\int_u^r\frac{D(x)-M}{x^2 q(x)^2}\,dx,\qquad
 y(r)=\frac{u^2q(r)^2}{r^2q_u^2},\qquad
 R(t)=\int_u^v H(r)(1-t y(r))^{-3/2}\frac{dr}{r^2}.
\]
Assume D continuous. The question is whether the readings force
\(H=0\), hence \(D=M\) everywhere on this band to first order.

## Exact recovery

**Accumulating launches.** The power series of \((1-ty)^{-3/2}\)
has strictly positive coefficients in ty and converges uniformly for
\(|t|\le t_0<1\), since \(0<y\le1\). Thus R is analytic for \(|t|<1\).
If it vanishes for distinct sines accumulating anywhere in \([0,1)\),
it vanishes identically. Every moment \(\int H y^j\,dr/r^2\) is zero.
Since y is strictly monotone, polynomials in y approximate H uniformly
on the band. Consequently \(\int H^2\,dr/r^2=0\). Accumulation only at
grazing incidence falls outside this argument.

**Finitely many crossings of the target.** If \(D-M\) has at most k
sign changes, H has at most k too. Starting from \(H(u)=0\), successive
alternating nonzero values of H require successive increments of those
same alternating signs, hence corresponding signs of its derivative.

For increasing positive \(t_i<1\) and increasing \(0<y_j\le1\), every
square matrix with entries \((1-t_i y_j)^{-3/2}\) has positive determinant.
Indeed truncate the series to at least as many terms as rows.
Cauchy–Binet expands the determinant into positive coefficients times
products of two generalized Vandermonde determinants on the same
increasing integer exponents. Each is positive. To see nonvanishing,
divide a combination of d nonzero terms by the smallest power.
If it had d distinct positive zeros, its derivative would have at
least \(d-1\) by Rolle's theorem, impossible by induction from the
one-term case. For the sign,
factor out the smallest power in every row and send the smallest node
to zero, reducing the determinant to the previous size. The positive
term from the first d powers persists in the infinite-series limit.

Suppose H is nonzero with j sign changes. Choose j separating y values,
one for each change, allowing a point in an intervening zero interval.
Use any \(j+1\) launches and form the determinant with those fixed
columns in increasing order and one last column at variable y.
It flips sign at each separator and vanishes nowhere else. Up to an
overall sign it agrees with H wherever H is nonzero. Its integral
against \(H\,dr/r^2\) is strictly positive, yet expansion in the last
column expresses it as a linear combination of zero residuals.
This proves sufficiency. For a polynomial departure of degree at most
k the count is sharp in that class, since k linear readings on
\(k+1\) coefficients leave a nonzero kernel. No such degree or
sign restriction on v4 follows from the comparison itself.

## What resolution can hide

Even at fixed \(m=M\), a smooth perturbation H of the target lapse
variation \(n=\delta\log N\) adds \(r^2q^2 H'\) to D. For d prescribed
launches take \(d+1\) smooth bumps of H with disjoint supports strictly
inside the band. A nonzero linear combination kills all d residuals.
It preserves the endpoint clock ratio and all proper spatial volumes.

For a stronger control let \(H_j=\chi(r)\sin(jr)/j\), with a nonzero
smooth cutoff supported strictly inside. The maximum departure of D
stays bounded away from zero for large j. Yet repeated integration by
parts makes R smaller than any fixed inverse power of j, uniformly
over the launch sines. The kernel and all its radial derivatives are
uniformly bounded on that support even as \(s\to1\). Thus a bound on
measurement errors alone gives no uniform pointwise force bound over
smooth profiles. The result supplies a conditional inference, with the
physical source, paths, volume moments and resolution still to establish.
