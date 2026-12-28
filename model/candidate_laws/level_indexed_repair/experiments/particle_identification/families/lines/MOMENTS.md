# Seven cosine readings can identify three visible frequencies

Prepare the same independently identified target at rest on every trial. Measure its normalized, phase-referenced autocorrelation at seven equally spaced delays on one calibrated local clock. This is a proposed measurement. The existing optical reports use a different detector. The certificate below assumes a common positive spectral measure, unchanged preparation, calibrated gain and phase reference at every delay, and a common vacuum energy or an independently calibrated transition as the energy zero. Changing that reference can shift every inferred absolute energy. [Finite support and exterior-weight implications](Lines.lean) · [Exact arithmetic and controls](moments.py)

Write the readings as \(C_k=\int\cos(k\omega\Delta)\,dP(\omega)\), for \(k=0,\ldots,6\), with \(C_0=1\). The observable frequency coordinate is \(x=\cos(\omega\Delta)\). Its power moments follow by expanding the cosine into two complex exponentials:
\[
 \mu_k=2^{-k}\sum_{j=0}^{k}\binom{k}{j}C_{|k-2j|}.
\]
Build \(G=(\mu_{i+j})_{i,j=0}^2\). Require positive definiteness. Solve \(Gb=-(\mu_3,\mu_4,\mu_5)^T\) for the monic cubic \(p(x)=x^3+b_2x^2+b_1x+b_0\). This uses only \(C_0,\ldots,C_5\). Reserve \(C_6\) for the squared residual
\[
 \eta=\int p(x)^2\,dP=\mu_6+b_0\mu_3+b_1\mu_4+b_2\mu_5.
\]
The normal equations make this the minimum squared residual among monic cubics. Exact zero forces a positive measure to be supported on the roots of \(p\). Positive definiteness of \(G\) excludes one or two support points, since a nonzero quadratic would vanish on both. Thus there are exactly three distinct visible \(x\)'s with positive weights. Their weights follow from the first three moments by the invertible Vandermonde system. A strictly positive minimum rules out every measure on at most three points under the same hypotheses.

**The seventh reading is necessary in general.** At \(x_j=(j-3)/4\), use weights \(\binom6j/32\) on the odd indices or the even indices separately. These normalized positive preparations have respectively three and four distinct frequencies on the branch \(0\le\omega\Delta\le\pi\). Both yield \((C_0,\ldots,C_5)=(1,0,-13/16,0,7/16,0)\) and train the same cubic \(x^3-x/4\). The held \(C_6\) is \(-1/4\) versus \(-19/256\), a gap of **45/256**. The squared residuals are **0** and **45/8192**. These exact controls contain no new detector exposures.

**Finite accuracy.** Take any measured or prescribed cubic and closed candidate frequency windows. If \(|p|^2\ge m>0\) outside the windows, their exterior weight is at most \(\eta/m\). For the control cubic and windows of radius 1/8 about its three roots in \(x\), the infimum of \(|p|\) outside is 15/512. A verified upper bound \(10^{-6}\) on its squared residual therefore limits exterior weight to 0.117%. With uncertainty in the trained coefficients, freeze a trial cubic and propagate enclosures for *all seven* readings through the full expansion of \(p^2\) to bound its true residual. Rejecting every three-line fit needs a positive lower bound on the *minimum* over all moments compatible with those enclosures. Exact normalization or separately bounded loss and reference drift are prerequisites.

Mapping a visible root back to one physical period requires a bandwidth or extra clock spacing resolving the cosine's sign and whole-turn aliases. Invisible modes, coincident frequencies and unresolved width can conceal species. Decay, a continuum and varying preparations can give positive residuals. For a rest-mass inference, establish that each observed line belongs to the specified target and calibrate frequency against physical energy on that same preparation.

Run `python3 -I -S -B moments.py` here.

For the general finite-rank moment theorem, see [Curto and Fialkow, *Truncated K-moment problems*](https://arxiv.org/abs/math/0507067).
