# One relative phase checks the missing weak weight

A charged-current ladder can identify a doublet and two singlets while leaving their pairing ambiguous. The central phase comparison below tests each pairing independently of the neutral beam used in the [two-channel rate theorem](../RATES.md). It is a forecast for enrolled matter probes. The [Level 202 gateway receipts](../../photon/gateways/README.md) establish which ports were used and leave the action on a travelling matter probe open.

### The scalar conversion

Orient the weak frame by the lower component of the scalar doublet, with weights \((-1/2,h)\). On channel \(i\) the proposed left component has \(T_3=\sigma_i/2\), \(\sigma_i=\pm1\), and the right component is a singlet. The conversion takes the right component and the oriented scalar (its conjugate for \(\sigma_i=+1\)) to the left. If the two sides acquire the same central phase, their hypercharges satisfy

\[
Y_{Li}-Y_{Ri}+\sigma_i h=0.
\]

The left-minus-right neutral amplitude is then \(\sigma_i(ga/2-hg'b)\). Thus the two-channel rate test selects the stabilizer of **this** scalar, \(ga=2hg'b\), even when the two matter hypercharges are unknown. The paper uses \(h=1/2\). Rescaling all hypercharges by a common factor requires an inverse rescaling of the central rotation angle and coupling to preserve the same physical responses. [Scalar stabilizer and permitted couplings](../../../../../../../paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.tex#L1739)

### A finite calibration on the exterior roster

Use the paper’s integer convention \(q=6Y\), so \(q_H=3\). Its one-cell exterior doublets have \(q_L\in\{-3,-1,1,3\}\). The singlets, including the vacuum and top exterior line, have \(q_R\in\{-6,-4,-2,0,2,4,6\}\). For every allowed enrollment the defect \(k=q_L-q_R+3\sigma\) is even and lies between −12 and 12. A central turn through \(2\pi/7\) multiplies the relative amplitude by \(\exp(2\pi i k/7)\). Its return is unity exactly when \(k=0\). Every smaller positive order leaves a wrong pairing with a unit return on this menu. [Paper’s exterior roster](../../../../../../../paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.tex#L1464) · [Checked component table](../../../../../../../Lean/Screen/ExteriorSelection.lean#L31) · [Binding to exterior occupations](../../../../../../../Lean/Screen/ExteriorComponentBridge.lean#L94)

Compare the same nonzero conversion on two coherent arms. Apply the independently calibrated central turn **after** conversion on one arm and **before** conversion to both incident factors on the other. Recombine the same final channel. The measured quantity is a relative fringe against a physical reference. Calibrate arm balance, background, phase zero and visibility with matched openings, including a known nonzero phase. Any reference exchanging charge during conversion must have its phase response accounted for. A disconnected conversion has no fringe. Its zero count cannot certify the pairing.

With the zero-turn arms set in phase, let \(V>0\) be their calibrated visibility on a fixed enrolled sample. The bright fraction drops by \(V(1-\cos(2\pi k/7))/2\). A wrong pairing drops it by **at least \(V\sin^2(\pi/7)\approx0.188255V\)**. An upper uncertainty bound on the measured drop below this threshold excludes every wrong pairing, using the lower calibration bound on \(V\). Count losses and propagate errors from the zero and turned settings. For a complex fringe measurement the nearest wrong unit return is \(2\sin(\pi/7)\approx0.867767\) away. Repeat on both channels with the same scalar reference.

The sevenfold test requires independent support for the admitted weights and the scalar normalization. For another scalar use \(k=q_L-q_R+\sigma q_H\) and choose a turn resolving that roster. For example \(q_H=5, q_L=3, q_R=-6,\sigma=1\) gives \(k=14\) and passes the sevenfold return. Unbounded representations also admit aliases. This reading determines a relative weight on the declared menu. Family membership and absolute electric charge require other observations.

### A false positive with the ordinary quark weights

Hold the scalar and ladder orientation fixed. Take the colour-triplet doublet with \(q_L=1\) and enroll its singlets in exchanged order, \(q_R=-2\) for the upper member and \(+4\) for the lower. At \(g=g'=1\) the unnormalized direction \((a,b)=(-1,1)\) gives **equal signed left and right amplitudes** on both channels, \(-1/3\) and \(+2/3\). The right rates differ, \(1/9\) and \(4/9\), despite the field being off the scalar’s photon line. The central comparison gives \(k=+6,-6\), both resolved by the specified turn. Restoring the original singlet order gives \(k=0\) on both. [Dictionary to physical singlet weights](../../../../../../../Lean/Screen/MatterGrammarIndexBridge.lean#L32) · [Replay the finite check](central.py) with `python3 -IBS central.py`.
