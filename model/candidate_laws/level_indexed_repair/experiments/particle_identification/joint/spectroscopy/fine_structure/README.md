# Which optical doublet can establish spin one half?

**Two separated bands of light can identify the spin of the same bound matter that produced them, without measuring its angular momentum in absolute units.** The implication requires an independently established linear spin–orbit interaction, an isotropic orbital preparation and a complete calibrated line-strength measurement. The supplied Level 202 chamber can also produce a two-line signal with spin-independent shifts. [Chamber control](NATIVE.md) · [Exact rivals](branches.py)

## The measured premise

Enroll one radial electric-dipole transition from orbital \(\ell=0\) to \(\ell=1\). The initial spin \(s\) of the degree of freedom being tested is unknown and can vary across the enrolled ensemble. Control other coupled spins, nuclear structure, recoil and unrelated lines. Excite the three final orbital components with equal weight independently of spin. This ordinarily requires several beam directions and polarization settings. Correct for the optical response, detection efficiency and loss so every populated component contributes its normalized dipole strength. Raw peak heights need not have these weights. With the splitting switched off, verify a common reference frequency. When it is switched on, bound shifts of this reference separately, and test or derive \(a\,\mathbf L\cdot\mathbf S/\hbar^2\) in **frequency units** on the same orbital manifold, with unknown \(s\). The coefficient \(a\) may differ across classes. Assuming a two-component Pauli spinor at this step would already specify the answer. [Dipole strengths and frequency factors](https://physics.nist.gov/Pubs/AtSpec/node17.html) · [Angular momentum addition](https://www.math.ucdavis.edu/~bxn/introduction_to_qss-lecture4-su2.pdf)

Measure integrated strength in two windows of frequency shift relative to the unsplit reference. Both windows must stay at least \(d>0\) away from zero, and each must be narrower than \(d\), including uncertainties in the common baseline. Resolve sampling aliases or independently bound the frequencies within one unwrapped band; two cells on a sampled phase circle are insufficient. For a given \(s\), adding orbital one gives a branch for each allowed \(J\), with
\[
x_J=\tfrac a2[J(J+1)-2-s(s+1)],\qquad p_J=\frac{2J+1}{3(2s+1)} .
\]
Equal orbital population leaves spin arbitrary: tracing the \(J\)-projector over the three-dimensional orbital space gives a scalar on spin \(s\), by rotational symmetry. Its trace is \(2J+1\).

| Spin | Frequency shifts | Normalized strengths in that order |
|---|---|---|
| \(0\) | \(0\) | \(1\) |
| \(1/2\) | \(a/2,\ -a\) | \(2/3,\ 1/3\) |
| \(s\ge1\) | \(a s,\ -a,\ -a(s+1)\) | \((2s+3), (2s+1), (2s-1)\), each divided by \(3(2s+1)\) |

For \(s\ge1\), if the middle branch \(-a\) is inside either window, \(|a|\ge d\). The three branches then lie at least \(d\) apart, so one falls outside both windows. Any such branch carries at least **one ninth** of the normalized strength. A scalar or an unsplit component lies at the reference. Thus if the observed fraction outside both windows is at most \(\epsilon\), at most \(9\epsilon\) of the *enrolled dipole strength* can come from spins other than ½. Arrival in the two windows with complete strength forces spin ½ exactly, without assuming the matter was a fermion. An independently established half-integer sector improves nine to six. The result concerns detected matter classes with the stated oscillator strength. For finite linewidths, bound migration into the two windows (including tails and backgrounds) before using the limit. [Finite inequality](Doublet.lean)

If \(a\) is common and nonzero, even unresolved frequency moments constrain spin. At the measured centroid the variance is \(m_2=(2/3)a^2\langle s(s+1)\rangle\) and the third moment is \(m_3=-(1/3)a^3\langle s(s+1)\rangle\). Thus \(a=-2m_3/m_2\) and \(\langle s(s+1)\rangle=3m_2^3/(8m_3^2)\) when \(m_2>0\). Frequency units cancel in the latter expression. Heterogeneous \(a\) or spin-independent frequency broadening can change the inference.

## Why the linear interaction has to be established independently

Even rotational invariance, the unsplit calibration and exact 2:1 strength do not by themselves determine spin. For spin one, let \(X=\mathbf L\cdot\mathbf S/\hbar^2\). Its eigenvalues at orbital one are \(-2,-1,1\) with strengths \(1/9,3/9,5/9\). A rotationally invariant shift \(\delta[1+\tfrac32(X+2)(X-1)]\) puts the first and third at \(+\delta\) and the middle at \(-2\delta\). It gives **the entire same spectrum** as spin ½ with \(a=2\delta\), even as the common drive is varied. For this particular rival, a second independently prepared isotropic orbital manifold with \(\ell=2\) is decisive. Its spin-one multiplet dimensions are 3, 5 and 7; no grouping gives the spin-half strengths \(2/5,3/5\). Higher spins can still imitate unresolved groups. [Exact strength and control calculation](branches.py)

The line test identifies the angular response of the matter degree of freedom selected by the preparation. Naming it an electron also requires its signed electric coupling and the lightest charged-lepton mass on the same preparation. Identifying the emitted signal as a photon requires a calibrated count of quanta of that electromagnetic field. A classical wave can excite a dipole line.
