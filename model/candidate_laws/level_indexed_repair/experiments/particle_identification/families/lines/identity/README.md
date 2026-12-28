# Which mass measurements distinguish three charged families?

On the Level 202 capture guide, receiver \(8\cdot4^{202}+18\) gets the same final payer at credit 2, 1 or 3 according to the starting offset. Shortening one clock rail changes these ranks to 3, 1, 3. Direct deposits reproduce the signal ranks. An effective account can preserve every one of these distinctions while assigning the same rest mass to all three charged families. [Paid detector, clocks and controls](../../capture_clock/README.md)

Take three copies of the same charged representation. A gauge generator acts as \(T\otimes I_3\), with the same gauge currents and anomaly traces for either of the following rest-mass assignments on the internal family index:

\[
M_A=mI_3,\qquad M_B=m\,\mathrm{diag}(1,2,3),\qquad m>0.
\]

Both leave the lightest mass at \(m\). In a full generation keep every other gauge representation and coupling fixed. The charged-lepton Yukawa line permits either assignment on a gauge-trivial family index. The two extensions reproduce the same recorded opening and paid guide responses by keeping their entire visible law; the family index is an added hypothesis. This construction says nothing about the masses of three spatial directions in an irreducible rotation band. [Gauge theorem](../../../../../../../../paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.tex#L1779) · [Spatial rotation test](../../TURNS.md)

**Which instruments agree?** Let \(h\) be the complete visible history, including the observer's clock. For recorded outcome \(a\), let the unobserved Kraus alternatives be \(K_{h,a,k}\otimes U_{h,a,k}\). Each \(U\) is unitary on family and can depend on the mass assignment. Use the same visible \(K\)'s in both extensions, with the usual completeness over \(a,k\). For every visible effect \(E\), the adjoint of this outcome map sends

\[
 E\otimes I\ \longmapsto\ \Big(\sum_k K_{h,a,k}^{\dagger} E K_{h,a,k}\Big)\otimes I.
\]

Working back from \(E=I\) at a leaf proves identical probabilities for **every finite adaptive history** when the two openings have the same visible marginal. Arbitrary initial correlations with family are allowed. A visible coherent recombination of two *different* family operations is outside this instrument class. The construction shows compatibility with the paid records; the books alone do not prove a microscopic factorization of their meters.

**A measurement that separates the extensions.** Prepare an equal mixture of the three families, split the same charged excitation coherently between two paths, apply \(e^{-iMt}\) relative to the reference path, and recombine in the plus/minus basis. Use \(\hbar=c=1\), independently calibrated differential proper time \(t\) and reference phase zero. At \(t=0\) both give \(P_+=1\). At \(mt=\pi\), the family phases on the delayed arm are \((-1,-1,-1)\) or \((-1,+1,-1)\). The plus probabilities are **0 and 1/3**. Randomizing the relative path phase gives \(1/2\) for both. This prediction requires a calibrated rest-energy scale, equal family weights, coherent transport of that excitation, a phase reference and a recombiner that preserves path coherence. None is established by the capture ranks. The comparison tests these two assignments; a general count of resolved energies requires more delays. [Seven-delay rest-spectrum test](../MOMENTS.md)

Run `python3 -IBS check.py` here. The check reads the paid receiver books, verifies the complete visible effects in a two-stage adaptive example with unobserved alternatives, and evaluates the phase comparison in exact arithmetic.
