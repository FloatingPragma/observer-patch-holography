# How quickly can the signed load change?

**2a · Observer measurements.** On the original Chime II repair, a smooth signed sum of the loads has a vanishing change over a crossing time measured in local passes, in the refinement limit specified below. The active conditional mean has dissipation on the scale of the graph Laplacian. It cannot have a weakly damped wave branch. These statements concern this load reading. They leave other functions of the records open.

[Reader](native_load.py) · [Measured comparisons and input hashes](native_load.json) · [Stopping-time consequence](SURVIVAL.md) · [Repair specification](../chime/SPHERE.md)

## The four recorded preparations

The reader opens only each primary `home.json`. It joins each pair of comparison entries, verifies both input and output loads, verifies each local priority order and checks the first stop against every vacancy and double flag. There is no seed replay, intervention, extra meter or new preparation. Every three comparisons at one home give one local pass. Shared pass labels align these counts under the protocol. No physical duration is assigned.

Let \(X_i\) be the recorded load at home \(i\) minus one. Home 0 can form \(f^T X\) at each pass from the agreed journals. For this example, centre the minimum number of recorded contacts from 0 to each home by subtracting its spatial mean and normalize the resulting weight vector to Euclidean length one. The test horizon \(H\) is the maximum of the original contact counts. These are contact graph statistics. They need no positions or calibrated ranges. The local control reads \(X_0\) alone. The constant weighting gives zero change exactly.

| Homes | Joined comparisons | Passes to stop | H | Smooth variation squared | Largest absolute change through H | Local control change through H, maximum |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 20 | 150 | 5 | 5 | 0.82759 | 0.92848 | 0 |
| 80 | 14,520 | 121 | 11 | 0.22314 | 0.50000 | 1 |
| 320 | 26,880 | 56 | 23 | 0.05644 | 0.43387 | 2 |
| 1,280 | 771,840 | 402 | 47 | 0.01411 | 0.38161 | 2 |

For both readings, on every executed pass, the measured change decomposes into the averaging term and the weighted signed odd splits below, with absolute discrepancy below \(3\times10^{-16}\). The table is one stopped history per level. The conservative 95% prefix bound below is 3.16 for the last smooth reading. It does not resolve a small change at this size. The limiting conclusion uses the proof and the ideal independent preparation and split rules. Four pseudorandom histories cannot establish independence or an asymptotic exponent.

## The active first moment

For a contact oriented from the lower to the higher address write \(b=e_i-e_j\). Let \(B\) have the rows \(b^T\) in legal service order. Each recorded operation satisfies
\[
 X' = Q_b X+b\xi,\qquad Q_b=I-bb^T/2,\qquad
 \xi=(X'_i-X'_j)/2.
\]
The last scalar is zero or a fair signed half under the [fair rule](../../../paper/screen_microphysics_and_observer_synchronization.tex#L193) with fresh offers. Thus \(P=Q_{b_m}\cdots Q_{b_1}\) gives the conditional first moment for a pass authorized at its start. Disjoint contacts commute under the [priority rule](../../../paper/reality_as_consensus_protocol.tex#L696). No averaging over ballot orders is used. Reversing the projections on a test vector gives the coefficients for its observed split terms. The code applies these coefficients to the actual signed differences.

For any input \(x\) to the **linear mean** sweep, write \(z_j=b_j^T x_{j-1}/2\) with \(x_j=Q_{b_j}x_{j-1}\). Sequential substitution and orthogonal projection give
\[
 Bx=Mz,\quad M=2I+\operatorname{strictLower}(BB^T),\quad
 (I-P)x=B^Tz,\qquad
 \|x\|^2-\|Px\|^2=2\|z\|^2.
\]
Every edge touches at most four others. Both absolute row and column sums of \(M\) are bounded by 6. Its Hermitian part is \(I+BB^T/2\), so \(\|M^{-1}\|\le1\). Hence
\[
 \tfrac1{18}\|Bx\|^2\le \|x\|^2-\|Px\|^2 \le 2\|Bx\|^2 .
\]
Here \(\|Bx\|^2\) is the graph variation squared. This is a diffusive dissipation estimate. It does not identify a heat kernel or diffusion constant.

The skew part of \(M\) has absolute row and column sums at most 2. Since \(x^*(I-P)x=z^*M^*z\), any eigenvalue satisfies
\[
 |\operatorname{Im}\lambda|\le1-|\lambda|^2,\qquad
 |1-\lambda|^2\le3(1-|\lambda|^2).
\]
The latter bound uses \(\|B\|^2\le6\). A branch \(\lambda=1\pm i\omega h+o(h)\) with real nonzero \(\omega\) violates the first inequality. This excludes a propagating first moment with negligible attenuation per period for any rescaling with small step \(h\). It does not assume a symmetric pass, real spectrum or a complete eigenbasis.

## The actual stopped readings

Let \(T\) be the first authorized stop, including the opening check. The mean formula above is conditional on the history just before a pass starts. Conditioning on completing a specified number of future passes or on the eventual stopping time can bias the coins. For example, at the stop all \(X_i\) have the same weak sign. In general \(P^nX_0\) is not the conditional prediction on surviving histories. In the following formulas the subscript on \(X_n\) denotes pass number and \(X_0\) denotes the whole opening vector.

Fix the ballots. Start a mathematical sequence \(Y_0=X_0\), and write \(Y_{n+1}=P Y_n+\epsilon_{n+1}\), where \(\epsilon\) is the actual accumulated split contribution on each authorized pass and zero thereafter. It agrees with the recorded vector through \(T\). Only the inequality uses the continuation. It adds no events to any history.

A centred scalar has variance proxy \(v\) if its moment generating function at \(s\) is at most \(e^{s^2v/2}\). At each authorized contact, conditional on all previous answers, the recorded half split has proxy at most \(1/4\). In the reverse sweep the coefficient of this split for a final test \(g\) is \(b^Tg_{\rm current}\). Each projection decreases the squared norm by \((b^Tg_{\rm current})^2/2\). Iterated conditional expectation therefore gives the future noise in \(f^TY_{j+n}\), given the past at \(j\), proxy at most
\[
 \delta/2,\quad \delta=\|f\|^2-\|g\|^2,\qquad g=(P^T)^n f .
\]
The event of authorizing each pass is known before its contacts. Zero contributions obey the same bound. Independent initial loads minus one are centred in \([-1,1]\), so \(u^TY_0\) has proxy \(\|u\|^2\). The same upper bound holds at every deterministic \(j\) by the preceding estimate and induction.

Consequently \(f^T(Y_{j+n}-Y_j)\) has proxy at most \(\|f-g\|^2+\delta/2\). In the \(n\) reverse sweeps, summing the contact changes and using Cauchy–Schwarz gives \(|f^T(f-g)|\le\sqrt{n\|Bf\|^2\delta/2}\). Thus
\[
 \|f-g\|^2+\delta/2
 \le \sqrt{2n\|Bf\|^2\delta}-\delta/2
 \le n\|Bf\|^2 .
\]
A two-sided tail bound and union over deterministic prefixes imply
\[
 \Pr\left(\max_{0\le j\le H\wedge T}|f^T(X_j-X_0)|\ge r\right)
 \le 2H\exp\left(-\frac{r^2}{2H\|Bf\|^2}\right).
\]
This is per preselected reading. The [maximal estimate](SURVIVAL.md) removes the logarithmic cost of this union bound. For normalized tests with \(\|Bf\|=O(h)\) and \(H=O(1/h)\), signed load readings therefore freeze in probability. The spatial convention \(h=2^{-L}\) and one pass per putative wave step are explicit hypotheses. The estimate applies to smooth weights fixed independently of the answers. It leaves open other clocks, nonlinear history readers, and signals on longer time scales.

Run `python3 -I -B model/candidate_laws/chime_v2/native_load.py` from the repository root. The script requires NumPy and reads no other experiment.
