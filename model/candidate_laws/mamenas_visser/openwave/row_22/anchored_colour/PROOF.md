# Static work between co-tilted colour pins

## What the work meter measures

The commissioned material has two orthonormal colour modes in one native triplet. On that code the calibrated coherent auxiliary implements a phase on the odd eigenspace of the sharp exchange, $P^-=(I-S)/2$. Its phase derivative prices a local bond in units of $P^-$. A direct retained sharp comparison on an independent copy reads the same projector. Conditional transport of a data port to an opposite-sector vacancy gives the full unknown stock up to a tracked sign, including its correlations with spectators. Both claims were established on the routed instrument. The present 20 data sites and 20 shuttle paths are taken from that commissioning receipt. Each new polarized support is a distinct native neighbour, free of the old shuttle paths, phase hands and reference sites. For each support bond the receipt identifies a spare common mediator, a native phase-hand seam and a separate local reference. Reading each term on repeated independent specimens measures its expectation even for adjacent terms that fail to commute. [Commissioning and route proof](../../observer_metrology/mediated_exchange/PROOF.md) · [Source and route bytes](records.json)

The experiment enrolls the sum of all 20 data and 20 support bonds with this same unit coefficient. The supports stay in the pure first mode $u=(1,0)$. The two probes have coherent real polarization $v=(12,5)/13$ in the same keyed frame. An anchor present in a pure ray $a$ factors from every other stock. Its retained joint comparison therefore acts on its neighbour by $(I-|a\rangle\langle a|)/2$. This identity applies to entangled data. The finite-angle calculation uses the exact projectors at the measured tilt.

## Full finite-angle ground bounds

The two pure pins break the 20-site ring into free intervals of $n=d-1$ and $n=19-d$ sites. An interval has ordinary neighbouring exchange terms, a support penalty $|1\rangle\langle1|/2$ on each site, and a penalty $(I-|v\rangle\langle v|)/2$ at each end. At $n=1$ both endpoint terms act. At $n=0$ the two neighbouring pins coincide in polarization and the connecting comparison always reads plus. Each pin's own support pays $25/338$. The one-pin circuit has one free interval of length 19. Thus the two intervals can be minimized independently, including over interiors entangled across the cut, because the compressed Hamiltonian is a sum on disjoint factors.

In binary colour words the full interval matrix times 338 has integer entries. Each excitation contributes 169 on the diagonal from its support. Each unlike neighbouring pair contributes 169 to the diagonal and −169 to the interchanged word. Each pin end contributes 25 on colour zero or 144 on colour one, and −60 on the flipped word. On the freely correlated interior the operator dominates half the number operator, since every other term is positive. Only the all-zero product has number zero. By the min-max principle the second eigenvalue of every nonempty interval is at least 1/2. This also excludes a lower state in any other dimension if exactly the same odd-projector coupling is supplied there. The physical exchange calibration here covers the two-mode code.

For each length the stored integer trial vector has support on words of weight at most five. The work assay reads independent copies of these explicit pure trials. The certificate computes the moments of the **full** matrix, including terms that leave the trial space. For a trial with mean $m<1/2$ and variance $s^2$, the exact ground value obeys

\[
m-\frac{s^2}{1/2-m}\le E_0\le m.
\]

Indeed, the operator $(H-E_0)(H-1/2)$ is positive on every eigenvector. Its expectation yields the lower bound. All means, variances, lower bounds and differences are evaluated as rational integers. Floating-point diagonalization only proposes trial coefficients. Arbitrarily entangled interior competitors are included in the inequalities. The widest two-pin interval is below $8.4\times10^{-15}$ exchange units. A direct dense construction from SWAP projectors also checks small intervals on both two and three modes. [Integer trial vectors](vectors.json.gz) · [Full operator and certificate](spectrum.py) · [Independent small-interval tests](test_anchored.py)

Subtract the two one-pin minima and add the vacuum minimum, zero. The connected work is attractive at every measured distance. Its successive increases equal those of the two-pin minimum because the one-pin floor is independent of ring position. For any ring length, a product with the free sites all in $u$ gives a two-pin upper bound $3\sin^2\alpha$, where $\sin\alpha=5/13$. Only the support and up to two neighbours of each pin can pay. Thus work on this material has a length-independent ceiling even before using the much tighter interval certificate.

## Independently soluble small-angle mechanism

Set the two pins to $(\cos\alpha, s_i\sin\alpha)$, where the signs $s_i$ are equal or opposite. At zero tilt the nondegenerate all-$u$ interior has a gap of at least 1/2. Finite perturbation theory applies. The first derivative of the compressed Hamiltonian connects the vacuum only to one-excitation words at its ends. The vacuum Hessian preserves excitation number, and higher-excitation derivatives have a positive cost. Writing $x_j$ for the first-order one-excitation amplitudes and setting the pinned $x_i=s_i$, the minimized coefficient of $\alpha^2$ in the mean exchange work is exactly

\[
\frac12\min_x\left(\sum_j|x_{j+1}-x_j|^2+\sum_j |x_j|^2\right).
\]

The first sum follows directly from the two-port odd projector. The second is the measured support work. Imaginary components with the real boundary data minimize at zero. Equivalently, the explicit product with local ray $(u+\alpha x_j |1\rangle)/\sqrt{1+\alpha^2 x_j^2}$ supplies the upper coefficient and the preceding unrestricted linear variation gives the matching lower coefficient. Flipping the sign of the second mode everywhere equates the two signs of the common tilt. The remaining correction on each finite circuit starts at fourth order.

Let $A$ be the adjacency of the cycle and let $g_d=(3I-A)^{-1}_{0d}$. With $r=(3-\sqrt5)/2$ and cycle length $L$,

\[
g_d=\frac{r^d+r^{L-d}}{\sqrt5(1-r^L)}.
\]

Substitution checks the source at zero and the homogeneous recurrence elsewhere. The single-pin work coefficient is $1/(2g_0)$. For two equal tilts it is $1/(g_0+g_d)$, which increases up to the antipode. Reversing one pin gives $1/(g_0-g_d)$, which decreases. The connected equal-tilt response approaches zero exponentially with distance on longer cycles. The receipt independently solves the constrained 20-site linear system in rational arithmetic. This analytic mechanism and the finite bound above both require the polarized supports. With the supports parked any common ray can fill the ring at zero cost. Rotating all supports to $v$ also removes every odd comparison. [Exact linear system](spectrum.py) · [Source comparison and controls](records.json)
