# Why an observer still sees spatial variation after many repairs

**1 and 2a · Random openings on Tide.** Compare the delivered opening at homes 0 and \(20n^2-1\), where \(n=2^L\), using matched active writes on the origin journals. On the [centroid patch](WAVE.md), the exposure after \(r^2\) nearest-neighbour averages has a nonconstant smooth random limit on distances of order \(r\), for \(r\to\infty,\ r^2=o(n)\). Over the next \(O(r)\) writes this limit is stationary in the rescaled wave time. The local hand setting tends to the square root of this same exposure. This is a result for the [specified memory](law.py), with a deliberate normalization. The sign measurements have their own shot noise.

## Which source is recorded?

Let \(X_f=\mathop{\rm load}_f-1\) on the opening. A strict repair cancels opposite units, every other contact preserves the sum of squares, and at the stop all nonzero entries have one sign. Thus the two receivers can check
\[
 \sum_f X_f^2=2N_{\rm strict}+\left|\sum_f X_f\right|.
\]
Only the left side is needed at opening. Each face reports \(S_f=(7X_f^2-2)/\sqrt{10}\). The independent opening weights \(1,5,1\) give mean zero and variance one. Collapsing the sign makes interchanging vacancies and doubles invisible to this memory. It measures initial work plus surviving imbalance. A later repair or a moving excitation does not update that source.

Let \(u_0\) average the incident \(S_f\) at each corner. Let \(P\) average the corner and all of its neighbours with equal weights. For zero-based age \(j\) the next write uses
\[
 u_j=P^j u_0,\qquad Z_j=\sqrt{j+1}\,u_j,\qquad d_j=(1+\exp Z_j)^{-1}.
\]
By [duration](../unison_dwell/DURATION.md) all writes here exist with probability tending to one, under independent orders. Compute the potential coefficients from the opening alone first. Their law conditional on reaching the window differs by at most the probability of failure in total variation. There is no assumption of independent duration and opening.

## Limit and its covariance

Use affine physical lattice positions \(X\) of edge length \(\ell\), cell area \(A_*=\sqrt3\ell^2/2\), and coordinates \(y=X/r,\ s=j/r^2\). Here s denotes heat time. On any fixed compact ball and \(1/2\le s\le2\), every averaging cone stays strictly inside one parent face for large n. Couple the cone to the infinite triangular lattice by independent extension of its opening. Its zero-lag covariance is \(1/6\), each adjacent covariance is \(2/36\) because two faces are shared, and all the rest vanish. The covariance symbol \(C\) therefore has \(C(0)=1/2\). The averaging symbol is
\[
 P(k)=\frac{1+2\sum_{a=1}^3\cos(k\cdot v_a)}7
 =1-\kappa |k|^2+O(|k|^4),\qquad
 \kappa=\frac{3\ell^2}{14},\qquad C(k)=\frac{2+7P(k)}{18},
\]
with \(v_a\) at \(0,\pi/3,2\pi/3\). The constant in \(\kappa\) follows from \(\sum_a v_av_a^T=(3\ell^2/2)I\).

The array \(Z_j(X)\) converges in distribution on this scale, with any fixed number of scaled differences, to a smooth centred Gaussian process Z with
\[
 \boxed{\displaystyle
 E[Z_s(y)Z_t(z)] =
 \frac{A_*}{2}\frac{\sqrt{st}}{4\pi\kappa(s+t)}
 \exp\left(-\frac{|y-z|^2}{4\kappa(s+t)}\right).}
\]
In particular \(\operatorname{var} Z_1=7\sqrt3/(48\pi)\). Two distinct points differ with probability one. Without the chosen square root, the limiting share on this scale would be the constant \(1/2\).

### Proof of the mode and regularity claims

Take a smooth real even cutoff equal to one near the origin and supported where \(P>0\) in a reciprocal cell. For each of the two independent face orientations apply its finite incident-face averaging multiplier, this cutoff, and the Fourier multiplier
\[
 r\sqrt{s+r^{-2}}\exp(r^2s\log P(k))\exp(i r k\cdot y).
\]
The inverse coefficients on the face lattice define a smooth interpolation in mean square by summing against the independent centred \(S_f\). On lattice samples the discarded multiplier has variance contribution \(O(r^2 e^{-c r^2})\), since \(|P|<1\) away from zero modulo the reciprocal lattice. This follows from the strictly positive self probability and the generating neighbour steps. A union bound over \(O(r^4)\) samples still gives vanishing maximum error after multiplying by any fixed power of r. This covers all the required finite differences.

For the retained covariance use measure \(A_*\,d^2k/(2\pi)^2\) and change variables to \(p=rk\). The two multipliers produce \(C(p/r)\to1/2\) and the heat factor converges to \(\exp[-(s+t)\kappa |p|^2]\). A fixed number of derivatives in y or s adds at most polynomial factors in p times a common Gaussian majorant. Integration gives the displayed kernel and convergence of derivative covariances. Each individual face coefficient for any such derivative is \(O(1/r)\) by the same change of variables applied once. The squared coefficients sum to a bounded number. The independent bounded face draws hence satisfy the Lindeberg condition for every fixed linear combination, giving Gaussian finite-dimensional limits. Infinite sums can first be truncated with vanishing mean square tail.

On a slightly larger compact cylinder the expected squared Sobolev norms of every fixed integer order are uniformly bounded by integrating these derivative variances. Compact embedding into \(C^m\) for order greater than \(m+3/2\) gives tightness for each fixed m. Restricting back to lattice samples proves the assertion.

On the wave window \(s=1+O(1/r)\). Apply the above result with two derivatives and the smooth logistic function. Under a coupling realizing this convergence almost surely the share tends to \(d(y)=(1+\exp Z_1(y))^{-1}\) uniformly with scaled first differences. Its successive variations sum to \(O(1/r)\) on a fixed compact ball. A continuous positive function has a positive minimum there, depending on the realization. The [wave estimate](WAVE.md) thus applies on that coupling, giving joint convergence in law with the environment. No deterministic bound uniform in every random opening is claimed.

## An independent check

[Integer walk counts and Fourier quadrature](test_heat.py) give these covariances on the infinite regular lattice. The separation is \(\lfloor\sqrt j\rfloor\) steps along one edge direction. Both columns include the factor \(j+1\).

| Averages j | Variance of Z | Covariance at that separation |
|---:|---:|---:|
| 0 | 0.166667 | 0.166667 |
| 4 | 0.087496 | 0.053568 |
| 16 | 0.082357 | 0.047171 |
| 64 | 0.080904 | 0.045451 |
| 256 | 0.080528 | 0.045014 |
| Limit | 0.080402 | 0.044867 |

The small spheres have exceptional corners and finite size. Their forecasts use their own incidence and reports. The asymptotic window is a vanishing fraction of the full settlement, and gives no persistent variation guarantee after global mixing. A compact opening perturbation has a heat response on this scale. Its Gaussian profile does not give a static inverse-distance potential.
