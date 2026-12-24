# A three-range test for the same packet signal

[Hinge](README.md) · [Reference words](records/reference_20.json) · [Predictions from four observers](PANELS.md) · [Clock test](PHASE_READOUT.md) · [Checks](test_release.py)

**OPH-09 to OPH-17 · 2a and 2b · Conditional prediction.** If a scalar inferred from the packet means gravitates according to the specified transverse tidal law, a freely falling pair should have a larger intermediate separation than linear interpolation of its first and last separations predicts. The prediction works for initially converging and diverging probes. The packet archive supplies the signal differences. The gravitational law, source calibration and probe correspondence remain open.

## The four readings

For home 0 in the reference numbering take the incoming triplets 5, 6, 7 and 8. Let $m_t$ be their integer sum divided by $3^{t+1}$. [Each of five groups](PANELS.md) can predict these four means using earlier records. For openings 321 and 881 respectively the differences $m_7-m_6$ are $11333/2187$ and $-12460/2187$.

Associate each of the four wavefronts with a reading of a calibrated probe. Let $L<p<q<H$ be the corresponding proper times, with gaps $a,b,c$ and total $T$. Assume the measured scalar has values $\phi=g m$ on these wavefronts for a fixed gain $g$. For a transverse freely falling pair with small positive separation $D$, assume the response
\[
 D''=-4\pi G D (\phi')^2,\qquad G>0.
\]
For example this holds for the transverse distance proportional to $1/f$ in a null scalar model with $f_{uu}=4\pi G f\phi_u^2$ and proper time increment $d\lambda=du/f^2$, by two differentiations. This example supplies its own dynamics. The agreement of causal order alone cannot select it.

## The comparison

With $D_*=\min(D_L,D_H)$ the probe must read
\[
 \frac{D_p-(1-a/T)D_L-(a/T)D_H}{D_*}
 \ \ge\ 4\pi Gg^2\frac{ac}{Tb}(m_7-m_6)^2 .
\]
Subtract the chord through the endpoint values. The resulting function at $p$ is the integral of $-D''(t)$ times $(\min(p,t)-L)(H-\max(p,t))/T$. All contributions are nonnegative. On $[p,q]$ the kernel is at least $ac/T$ and concavity gives $D\ge D_*$. The integral of the squared derivative of the scalar on that interval is at least the squared difference divided by $b$, by Cauchy–Schwarz.

Only the gap ratios enter. The clock theorem for packet phases alone cannot equate these to probe gap ratios. A flat test scalar without gravitational response gives the same packet values and permits an affine drift with zero excess. Resolve the comparison by matching the four events independently, measuring the three separations and bounding the gain, gap ratios, coupling and any non-gravitational deflection. With uncertain readings use the least absolute difference compatible with the scalar intervals, the least compatible right side and the greatest compatible left side to test an exclusion.

The example predicts a sign and a bound given a proposed response. It does not derive the identification with stress, stationarity at fixed proper volume or the tensor law. Those are needed for [the Einstein chain](../../candidate_laws/REQUIREMENTS.md#gravity).
