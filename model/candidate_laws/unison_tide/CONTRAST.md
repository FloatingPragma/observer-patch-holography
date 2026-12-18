# A wave prediction on the actual reports

**2a · What a receiver can test after a long history.** In a delivered Tide journal take a fixed interval of active writes. Compare the final rate with a weighted sum of the first rate, the first opening position reports and the intervening signed transfers. The discrepancy has an exact Gaussian law. It needs no prior for the motion already present. On the [growing patch](HEAT.md) its covariance converges to a functional of a 2+1D scalar wave in the measured exposure. The receiver uses the specified discrete response to form the discrepancy. This is a limit for **these contrasts**. Replacing the weights by continuum approximations on arbitrary raw, possibly very large, readings needs a separate error bound.

[Receiver calculation](residual.py) · [First eight histories](records/) · [Results](residual.json) · [Independent forward check](test_residual.py)

## Finite identity

Use indices \(0,\ldots,k\) local to the interval, \(k\ge1\). Let \(G\) be the weighted edge difference, \(m>0\) the pin, \(B=(G\,;\,mI)\) stacked vertically, \(h=s=1/3\), \(D_j=\mathrm{diag}(d_j)\). The reported inputs are

* the rate vectors \(y_0,y_k\),
* the vector \(z_0\) stacking the mean of the two simultaneous seam reports with the first pin readings,
* the impulses \(F_j=G^T J_j\) computed from the recorded signed transfers for \(1\le j\le k\),
* the opening and comparison chart needed for \(D_j,G,m\).

No other position or rate enters the statistic. Use [the declared linear instrument](../unison/candidate.py) and [Tide correction](law.py) to prove its distribution. Write \(K_j=G^T W_j G+m^2I\), where \(W_j\) holds the two-endpoint means of the shares. Put \(M_j=h(K_j+K_{j+1})/2\). The intermediate variables in this derivation are the displacement at opening and momentum after the first kick. They need never be estimated. Conditional on the entire load path,
\[
\begin{aligned}
 z_0&=Bx_0+\nu,\qquad y_j=p_j+\epsilon_j,\\
 x_{j+1}&=x_j+hD_jp_j+\zeta_j,\\
 p_{j+1}&=p_j-M_jx_{j+1}+F_{j+1}+\xi_{j+1}.
\end{aligned}
\]
The displayed noises are independent centred Gaussians with covariances \(I/s,I/(2s),sI/2,sB^TB/2\), in order. Indeed a seam's report difference is independent of its mean error and controls the allocation. The two half recoils between consecutive rates are fresh. Exposures depend only on the initial loads. Thus the stop does not select these noises. The first drive and opening recoil are already included in \(p_0\). This argument uses the exact Gaussian law. A controller that conditioned later exposure on measured rates would require another analysis.

For a terminal test vector f set \(b_k=f,\ a_k=0\) and run backwards,
\[
 a_j=a_{j+1}-M_j b_{j+1},\qquad
 b_j=b_{j+1}+hD_j a_j .
\]
The following coefficient vector satisfies \(B^Tc=a_0\),
\[
 c_{\rm edge}=-h\sum_{j<k}\tfrac12(W_j+W_{j+1})G b_{j+1},
 \qquad c_{\rm pin}=-hm\sum_{j<k} b_{j+1}.
\]
Substitution into each step and summation give the **observable**
\[
 R=f^Ty_k-b_0^Ty_0-c^T z_0-\sum_{j<k} b_{j+1}^TF_{j+1}
 =f^T\epsilon_k-b_0^T\epsilon_0-c^T\nu+
 \sum_{j<k}(a_j^T\zeta_j+b_{j+1}^T\xi_{j+1}).
\]
This proves exact cancellation for any incoming \(x_0,p_0\). In particular, conditional on the loads and pre-interval history, R has mean zero and variance
\[
 V=\frac{\|f\|^2+\|b_0\|^2}{2s}+\frac{\|c\|^2}{s}
   +\frac{s}{2}\sum_{j<k}\left(\|a_j\|^2+\|Bb_{j+1}\|^2\right).
\]
It need not have mean zero conditional on the noisy first readings. Polarize for multiple terminal tests on the same interval. Disjoint intervals selected from the load record use independent noises. Touching intervals sharing an endpoint cannot be counted this way.

## Continuum law for these contrasts

Take age \(\lfloor r^2\rfloor\), \(k\delta\to T>0\) with \(\delta=c_0h/r\), and \(f_r=J_r I_r f\) for a fixed smooth compactly supported plane test f. Here \(J_r=\alpha_r\mathrm{diag}(\sqrt{A_i})\) as in [the wave estimate](WAVE.md). For the exposure limit d let \(\phi(\tau)\) solve
\[
 \partial_\tau(d^{-1}\partial_\tau\phi)=\nabla\cdot(d\nabla\phi),
 \qquad \phi(0)=f,\quad \partial_\tau\phi(0)=0 .
\]
Under the [heat coupling](HEAT.md), conditional variances converge to
\[
 \boxed{\displaystyle
 V_\infty=\frac{\|f\|_2^2+\|\phi(T)\|_2^2}{2s}
 +\frac1s\int_{\mathbb R^2}
 \left|\int_0^T d(y)\nabla\phi(\tau,y)\,d\tau\right|^2\,d^2y .}
\]

To see this, apply the symplectic inverse estimate to every suffix, from middle momentum to middle momentum. Removing the initial half kick from a full-step calculation changes only the initial momentum of its inverse data at that endpoint. Its norm is bounded there by \(\delta\|L_j g\|_r/2\le C\sqrt{L_{\rm full}[g]}\). The final inverse half kick on smooth terminal data costs \(O(\delta)\). Thus the displacements \(b_j\) converge uniformly in the scaled displacement energy to \(J_r I_r\phi((k-j)\delta)\). Time reversal changes the sign of momentum and preserves displacement for these initial conditions. The corresponding \(a_j\) have norm \(O(1/r)\) by conversion back to unscaled coordinates. Also \(\|G b_j\|=O(1/r)\), so the recoil variance is \(O(1/r+r/n^2)\). The pin coefficient has norm \(O(r/n)\).

For the remaining term, replacing every \(b_j\) by its smooth sample costs \(o(1/r)\) per gradient by the energy estimate. Replacing weights by d costs \(o(1/r)\) per step in the same norm. On a positive edge direction v,
\(G J_r I_r g=\pm\alpha_r\,\partial_v g/r+o(\alpha_r/r)\)
uniformly on the support, with sign fixed by orientation. Use \(\delta=c_0h/r\) in the time sum and \(A_*/r^2\) as area per lattice site. The factors cancel by
\(\sum_v vv^T=c_0^2\ell^2 I\) and \(\alpha_r^2=A_*/(r^2\ell^2)\), giving the second term of the formula. The two rate terms converge by quadrature.

For any finite linearly independent menu on the same interval the terminal error contributes a positive definite Gram matrix. Covariance convergence thus gives total variation convergence of the conditional Gaussian contrasts on the coupling. In the original formulation the exposure and contrasts converge jointly in distribution. A fixed compact patch lies within the chart and is available with probability tending to one. No assumption of a stationary incoming vacuum enters the proof.

For constant d the integrated gradient term equals \(\|f\|_2^2-\|\phi(T)\|_2^2\) by the Fourier sine multiplier, a useful normalization check. A different propagation law changes the weights in the test too. An identical record produced by a programmed exposure on a fixed screen passes all the same contrasts.

## Finite follow-up on the first panel

This diagnostic was added after the first scores. Begin after n writes and take disjoint windows of \(n+1\) reports with stride \(n+1\), discarding only the incomplete tail. Whiten each residual with its own predicted covariance. Test either the whole final rate vector or its four projections using the supplied chart's constant and three Cartesian coordinates times square root of area. Under each proposed model the sum of squared whitened errors has the indicated chi-square law. The four projections are a subset of the full test. These are goodness-of-fit comparisons, not likelihood ratios between different residuals.

| Level and readings | Windows | Degrees of freedom | Tide | Spatial mean | Antipodal | Exposure one | Omit transfers |
|---|---:|---:|---:|---:|---:|---:|---:|
| L1 all | 20 | 840 | 1.027 | 1.041 | 1.064 | 2.827 | 1.076 |
| L1 broad | 20 | 80 | 1.152 | 1.145 | 1.142 | 1.333 | 1.219 |
| L2 all | 60 | 9,720 | 1.023 | 1.162 | 1.535 | 18.885 | 1.048 |
| L2 broad | 60 | 240 | 1.059 | 1.061 | 1.065 | 1.138 | 1.065 |

Entries are chi-square per degree of freedom. For all L2 readings the upper tails are 0.0544 for Tide, \(3.56\times10^{-27}\) for a spatial mean and 0.000496 with transfers omitted. The broad L2 tests give 0.254, 0.247 and 0.233 respectively. This small-sphere detector resolves the spatial correction at full resolution. It leaves the distinction unresolved in the four broad patterns. These finite windows test the exact relation. They are outside the scale separation required by the limiting theorem.
