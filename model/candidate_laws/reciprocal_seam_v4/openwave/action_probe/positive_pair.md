# A positive joint reading of the signed current

**One fixed positive score recovers the price M for every real compact launch.** The E and D teams measure a phase on their own paths and compare outcomes from the same trial. Neither needs the other's wave or a joint quantum gate. They do need a supplied coherent measurement across sites **within** each path. A [calculated example](test_positive_pair.py) uses 404 sites per team and one terminal setting at either of two appointments.

## 2a · What earns the positive score

Keep the [signed launch and action](../row_26/mark_limit.md) at unit load. Write \(F\) for the sweep on one mark and \(U=F\otimes F\). On the occupied branch use the joint even and difference tap \(v=e\otimes d\) and columns \(U^{-j}v\). The label j is measured relative to the appointment. The occupied amplitude before normalization is \(\sqrt\pi\sum_j g_jU^{-j}v\). Keep p, the blank frequency. The appointment, tap profiles, clock unit \(1/N\), phase orientation and matched preparation are supplied.

A sweep eigenvalue on each side is \(e^{-i\alpha}\) or \(e^{-i\beta}\). Record their sum angle \(\theta=\alpha+\beta\) modulo a turn. The joint tap has spectral density w against \(d\theta/(2\pi)\). Its Fourier coefficients \(\int e^{-in\theta} w\,d\theta/(2\pi)\) are the [guide returns](../row_28/guide_current.md) \(W_n\). On the bulk line the series converges absolutely. Its density is nonnegative by the Gram identity. Only \(\Im W_1=-1/2\) and its reverse contribute to the odd part, hence
\[
 w(\theta)=u(\theta)+\sin\theta,\qquad u(\theta)=[w(\theta)+w(-\theta)]/2\ge|\sin\theta|.
\]
Use \(f(\theta)=\sin^2\theta/u(\theta)\), zero at a zero of u. This continuous score is between zero and one. Give blank zero. For real g the squared modulus of \(\widehat g=\sum_jg_j e^{ij\theta}\) is even. The mean over all trials is
\[
 p\pi\int f|\widehat g|^2w\,\frac{d\theta}{2\pi}
 =p\pi\int\sin^2\theta\,|\widehat g|^2\frac{d\theta}{2\pi}
 =pM/N.
\]
The signed score \(\sin\theta\) has this same mean. Thus f is a positive contraction commuting with the bulk sweep. This is an identity of means. The instantaneous action and the two scores need not agree on individual outcomes.

**Kinetic weight.** A second bulk solution is \(f_+=\sin\theta\,K_+\) with \(K_+=2\max(\sin\theta,0)/w(\theta)\), set to zero at zeros. Both factors \(K_+\) and \(f_+\) are positive contractions, since \(w\ge2\sin\theta\) on the positive half. The even part of \(w f_+\) is again \(\sin^2\theta\). This choice drops the entire negative half. A strictly positive kinetic weight cannot give a nonnegative product there. Interpolating \(K_+\) toward the identity preserves the real-launch means and restores a signed product. Those means alone do not fix a unique kinetic weight.

For the continuous f above, on any finite tap list with a blank collar, the finite columns and the bulk columns have equal Gram matrices, separately on each team. The map matching those columns is isometric. Pulling back the two bulk phase measurements therefore gives valid local positive operator valued measures on the two finite spans. With lag range h even finite menus suffice. Preserve each path's ordinary Fourier moments through h and the h+1 real cosine moments of the scored product through h. First average the scored functions over D, then discretize E. With that E menu fixed, discretize D. At either stage the averages of at most \(3h+1\) real continuous functions on a circle belong to the convex hull of their joint range, hence require at most \(3h+2\) nodes. The ordinary moments ensure the sampled phase vectors reproduce the local Gram matrices, so this specifies measurements, independent of g. This compression need only agree on the prepared columns.

## A direct finite implementation

At sweeps 360 or 408 before A, collect holders 1342…1745 on each path, with the four taps starting at 1542. Use \(N=960\), tap labels 318…402 and their real [superpositions](README.md). The single-mark eigenbasis of the 404-site open sweep defines the analyzer, leaving the free release unchanged. Each team reports blank or one of 404 outcomes. The combined phase can be scored without transmitting either stored wave.

For this analyzer use a finite polynomial instead of the bulk f. Write \(x=\cos\theta,\ T_j(x)=\cos(j\theta)\). Set
\[
 f_{84}(x)=(1+x)\sum_{j=0}^{84}a_jT_j(x),\qquad
 \sum_{j=0}^{84}\frac{b_{|i-j|}+b_{i+j}}2\,a_j
 =\tfrac12[ i=0]-\tfrac14[i=2],
\]
for \(0\le i\le84\), with \(b_k=\Re[W_k+(W_{k-1}+W_{k+1})/2]\). These equations use the blank calibration alone. Each left side is the cosine moment of the weighted joint phase. Matching the right sides proves the desired quadratic identity for the **whole** real launch list. The largest required lag is 169. Split this overlap between 84 forward and 85 backward sweeps from the taps. Neither reaches a wall. Both appointment packets also fit, with at most 90 sweeps from a tap.

The [test](test_positive_pair.py) solves the system over the rationals and checks all lags. It certifies \(a_0-\sum_{j>0}|a_j|>.005\), so the score is nonnegative. After expansion \(f_{84}=\sum c_j T_j\), \(\sum j^2|c_j|<43\) bounds its derivative in x. Exact evaluation at intervals of \(1/256\) gives a maximum below .86 on the grid, hence below .95 everywhere. A direct replay compares both phase scores to an independent coincidence scan for a separated and an overlapping launch at each stop, to \(2\,10^{-11}\) in M/N. With score mean error ε and blank error δ smaller than p, the error on M/N is at most \((\epsilon+\delta)/(p-\delta)\). Analyzer errors need independent calibration.

**Controls and scope.** In the same apparatus put amplitudes \((1,i)/\sqrt\pi\) on consecutive taps. The signed score divided by p becomes \(-1/8\), which no positive score can reproduce. Reversing the phase convention also reverses the signed price while preserving the positive score. The [ordered return](../row_28/guide_current.md) checks the convention. Pooling the separate marginals can lose the joint price [even with full local histories](marginals.md). These results supply a bounded comparison for a calibrated action on the real family. They establish neither an absolute rest energy nor a metric response.

Run the repository Python with pytest on test_positive_pair.py.
