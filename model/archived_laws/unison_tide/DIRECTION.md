# Can a common change of drift scale rescue the hand metric?

**2a and 2b · A spatial test.** On both L2 panels the relative position changes disagree with the simple hand scalar, even allowing a different overall drift multiplier at every active write. The optical comparison passes this check. L1 is unresolved. These are follow-ups on the [same histories](METRIC.md). No fresh settlement or independent confirmation of the earlier analysis is claimed.

[Receiver calculation](direction.py) · [All bookings and shared digests](direction.json) · [Noise and power checks](test_direction.py)

## What the receivers compare

Homes 0 and 79 at L1 or 0 and 319 at L2 agree on the active records. Count each matched write once. Take the opening exposure \(d\) reconstructed at that count from the delivered initial loads and the comparison chart. In the [canonical scalar comparison](METRIC.md), absorb every spatially uniform factor, including the mean normalization, into a free real number \(\lambda\) for that write. Test diagonal drift
\[
 A=\lambda a,\qquad a=d^\gamma,\qquad
 \gamma=0,\ 1,\ 3/2,\ 2
\]
for spatially constant, optical, hand in two spatial dimensions and hand with a fixed normal mode in three. Powers and products of corner vectors act componentwise. Keep the same calibrated positions, rates, drift noise and metering times. A change of detector that rescales the errors as well is a different hypothesis.

Use \(h=s=1/3\), weighted differences \(G\), pin \(m\), and \(B=(G\,;\,mI)\) stacked vertically. The opening vector \(z_o\) stacks seam means and opening pins. The closing \(z_c\) stacks closing edges and pins. Compare the rate \(y\) with \(\Delta=B^+(z_c-z_o)\) using the left pseudoinverse. Under the [instrument](../unison/candidate.py) and this candidate drift, given the incoming rate variable \(p\) after the first kick,
\[
 y=p+\epsilon,\quad \Delta=h\lambda a p+\nu,\quad
 \operatorname{Cov}(\epsilon)=I/(2s),\quad
 \operatorname{Cov}(\nu)=S_\Delta=2(B^TB)^{-1}/s+sI/2.
\]
The errors are independent centred Gaussians. They include both position imprecisions and the rate recoil. Neither \(p\) nor \(\lambda\) needs to be read or fitted. Both may depend on previous reports and the load path, provided the fresh errors keep this law.

## Turning a direction into a fair sign

Use the first write for prediction and score every later one. From the previous rate, previous closing position and current signed transfer impulse \(F_j\) form
\[
 \widehat p=y_{j-1}+F_j-\tfrac h2(K_{j-1}+K_j)B^+z_{c,j-1},
 \qquad K_j=G^T\operatorname{diag}(\overline d_{\rm edge})G+m^2I .
\]
The edge share is the two-endpoint mean. This [kick prediction](CONTRAST.md) is for sensitivity only. The seam comparison difference controlling the load is independent of the mean error. Conditioning on the entire load path therefore fixes the stop, exposures and impulses while leaving the required fresh noises independent.

Choose the rival \(b=d\), except use \(b=d^{3/2}\) against optical. Set \(W_0=S_\Delta^{-1}[a\widehat p,b\widehat p]\). Take the thin QR of \(\operatorname{diag}(a)W_0\) with nonnegative diagonal of R, allowing orthonormal completion on degeneracy. Put \(W=\sqrt{2s}\operatorname{diag}(a)^{-1}Q\). The predicted rival orientation is nonnegative by the Gram determinant and the QR sign convention.

Use two redundant opening comparisons to equalize the displacement errors. Orthonormalize the two columns \((e_i\,;\,-G_i^T/m)\) for the first two edge rows \(G_i\), obtaining \(N\). Then \(B^TN=0\), so \(\eta=\sqrt s\,N^Tz_o\) is a fresh standard Gaussian pair independent of both errors above, including the opening position estimate. Set
\[
 D=W^TS_\Delta W,\quad c=\lambda_{\max}(D),\quad
 V=W^T(a y),\qquad U=W^T\Delta+(cI-D)^{1/2}\eta .
\]
These two independent vectors have error covariances \(I,cI\). Their means are collinear under the hypothesis. Reflect both across their common mean line, taking any line if both vanish. This preserves the joint law and reverses \(\det[V,U]\). Ties have probability zero. Hence its sign is fair conditional on previous reports and the load path. Iterating gives the exact binomial reference for each panel under independent bookings. No assumption on the accuracy of \(\widehat p\) enters this proof.

For a sensitivity check put \(v=W^T(a\widehat p)\), \(u=hW^T(b\widehat p)\). With these proxy means the determinant has mean \(\det[v,u]\) and variance \(c\|v\|^2+\|u\|^2+2c\) by independence. Take their mean-to-standard-deviation ratio \(z\), and \(w=\min(.9,\max(0,2\Phi(z)-1))\). This normal approximation sets a predictable stake only. For signs \(s_j\) the product \(\prod_j(1+w_js_j)\) has expectation one under the null by conditional fairness. Its natural log is shown as a second score. The two scores share data.

## All outcomes

Each entry gives positive signs, two-sided binomial probability and log product, in that order. Positive points toward the specified rival. The shortest panel has little leverage, with summed squared stakes below 3 for every comparison. Omissions use length alone.

| Panel | Signs | Constant | Optical | Hand 2 | Hand 3 |
|---|---:|---:|---:|---:|---:|
| L1 | 70 | 40 / .282 / 1.08 | 39 / .403 / .59 | 34 / .905 / −.48 | 37 / .720 / .49 |
| L1 omit longest | 36 | 23 / .132 / 1.67 | 22 / .243 / .65 | 18 / 1 / −.31 | 19 / .868 / −.32 |
| L2 | 322 | 263 / 6.89e−32 / 87.22 | 168 / .469 / −14.48 | 202 / 5.70e−6 / 13.67 | 247 / 1.41e−22 / 58.90 |
| L2 omit longest | 205 | 164 / 1.28e−18 / 45.95 | 103 / 1 / −8.60 | 127 / .000761 / 6.87 | 158 / 3.12e−15 / 36.66 |
| Further L2 | 936 | 599 / 8.91e−18 / 75.21 | 470 / .922 / −7.81 | 532 / 3.22e−5 / 14.86 | 587 / 6.79e−15 / 56.98 |
| Further L2 omit longest | 690 | 448 / 3.76e−15 / 61.29 | 340 / .732 / −8.97 | 404 / 8.03e−6 / 14.34 | 443 / 7.81e−14 / 44.79 |

The constant comparison checks sensitivity to spatial variation and optical checks calibration on the generating rule. The tests propagate independent noise basis vectors from both raw seam ends through the detector and verify orientation with known motion and its reversal. A second calculation using an SVD pseudoinverse, Gram–Schmidt and a rank-one square root reproduced all 64 booking-by-hypothesis counts. The reference probabilities apply to each specified statistic under the continuous Gaussian model. The analysis is exploratory, with correlated hypotheses, reuse of earlier records and no adjustment for the research sequence. No finite rounding guarantee is assumed.

This constrains the spatial drift law in the supplied chart. The hand powers use the stipulated clock interpretation. The test does not independently measure that clock, establish its relation to proper time, or infer a bulk metric. Spatially varying canonical calibration, nonminimal couplings, different clocks and other holographic observables remain open. An apparatus programmed to give the optical readings passes the same test.

Run from the repository root with NumPy, SciPy and pytest.

~~~sh
python -m model.candidate_laws.unison_tide.direction
python -m pytest -q model/candidate_laws/unison_tide/test_direction.py
~~~
