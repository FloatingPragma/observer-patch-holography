# What two colour paths can share about the boundary

**An exact shared bit survives every sweep. It misses a change in energy by a factor of 17/15.** A boundary code built directly on the two paths gives a nonnegative edge entropy change from the blank. The central pulse would need a negative one at fixed proper volume. The failure extends to any fixed split of the bare holder registers, with the code assumptions below.

[Signed launch](mark_limit.md) · [Independent replay](test_guide_edge.py) · [Code identity](sector_area.md) · [Area comparison](sky_volume.md)

## 2a · A shared bit and a separate clock reading

Use the [two prepared paths](../row_28/guide_current.md) E and D, 3,088 holders each. Every holder starts with colour 1 on the blank. At a preset stop after unprobed AB sweeps, two continuing writes per sweep including waits, each side reports whether **any** of its holders has colour 2. The sides collect their reports separately, then compare. This needs a census, not just the four local taps. All trials count.

Let \(F=F_E\otimes F_D\) be one sweep. With the blank phase removed, each \(J(n)\Omega=F^{-n}J\Omega\) is a product of two single-mark packets. Write \(\psi=\sqrt\pi\sum_n g_n J(n)\Omega,\ b=\|\psi\|^2>0\). The [signed preparation](six_marks.md) on one pair is
\[
 \frac{\Omega-i\sigma\sqrt{\xi}\,\psi}{\sqrt{1+\xi b}},\qquad \sigma=\pm1.
\]
Each path separately preserves colour counts. Hence only 00 and 11 occur, with \(p_{11}=p=\xi b/(1+\xi b)\). The common hidden sign has no effect on either path's marginal.

Consider the code spanned by \(\Omega,\psi/\sqrt b\) for one fixed profile. Both sides recover the diagonal bit exactly. Tracing either side kills the cross term, so no local detector sees the relative phase. The occupied branch has reduced probabilities \(\lambda_i\), the squared Schmidt coefficients of \(\psi/\sqrt b\). On either side the spectrum is \(1-p,p\lambda_1,\ldots\), up to zeros. Thus
\[
 S_{\rm side}=H_2(p)+Z,\qquad Z=p\ell,\quad \ell=-\sum_i\lambda_i\ln\lambda_i .
\]
Here \(H_2\) is binary entropy in nats. A purity check would compare two occupied preparations with a whole-path swap on one side, giving mean \(\sum_i\lambda_i^2\). Such a coherent comparison, or full marginal tomography to find \(\ell\), is extra apparatus. The occupancy bit alone gives p.

There is even an exact saturating reference. For \(p_*=(1+e^{-\ell})^{-1}\),
\(S_{\rm side}=\ln(1+e^\ell)-D_{\rm KL}(p\Vert p_*)\).
The actual blank has \(p=0\). There the logical entropy \(H_2\) has infinite positive right slope in \(\xi\), and the edge slope is \(b\ell\ge0\). Replacing the blank by the maximizing mixture changes the experiment.

## A held translation

At \(N=960\) sweeps per label unit translate the wide pulse from \(1/2-1/32\) to \(1/2+1/32\). This multiplies the packet by \(F^{-60}\), a product of local unitaries on the two sides. All Schmidt coefficients and both occupancy distributions agree exactly. The replay gives \(b=.14487294,\ \ell=.14010632,\ \sum_i\lambda_i^2=.94524802,\ p_*=.53496940\) for both.

On fresh trials C instead compares signs across two pairs with one hidden sign. With the same labels \(s_n=1/8+n/N\), the measured [energy sum](sky_tensor.md) \(E_N=(\pi/N)\sum s_n h_n^2\) changes from 12.94893 to 14.67546. The ratio follows from reflection symmetry about the respective centres. Independent preparation signs erase this contrast without changing the occupancy test. The shell balance predicts the ratio 17/15 for volume responses at the same enclosing rims in the calibrated field limit. A translation-invariant edge rule cannot supply it.

**Which other shared labels does this exclude?** Require independent local binary detectors with no pre-shared resources, communication or access to the launch choice. Require agreement also on the individual occupied product launches \(J(n)\Omega\) throughout the sampled range. A product trial forces a deterministic common answer. Adjacent local overlaps have magnitudes \(1/\sqrt2,\sqrt{5/8}\), from the measured one-sweep E,D returns. Distinct deterministic answers would require orthogonality. Thus the answer is constant on the occupied span, by linearity of the unit or zero eigenspace of the effect. With blank agreement this leaves at most the occupancy bit.

For mismatch probability at most \(\epsilon\) on each product calibration, each marginal is within \(\epsilon\) of a deterministic bit, since mismatch is at least the smaller marginal probability on either side. The nearest bits agree for \(\epsilon<1/2\). Adjacent D answers cannot differ by more than their trace distance \(\sqrt{3/8}\), so the rounded bit is common to all delays when \(1-2\epsilon>\sqrt{3/8}\). Applying the square root of the wrong-answer effect to the superposition and using the triangle inequality bounds its occupied error by \(\pi\epsilon(\sum|g_n|)^2/b<114\epsilon\) on the two wide profiles.

## 2b · What scales with the number of paths?

For K pairs, choosing blank or occupied independently gives exactly \(K\ln2\) nats of noiseless shared capacity on these binary inputs, attained with uniform choices. The blank uses none. With the common sign and \(\xi=t/K\), tracing the D paths leaves a product on E, since each reduction is sign independent. The edge is \(Kp\ell\), still with slope \(b\ell\). Even a rule charging each occupied pair one lost bit has slope \(-b\ln2\), identical under the held translation.

If the **full capacity** were the entire entropy of a unit horizon with zero offset, one would infer \(\eta_K=K\ln2/(4\pi)\), hence \(K M=\pi E/\ln2\) under the [enclosing balance](shell_readout.md). The common-bit calibration proves neither horizon identification nor saturation. A multiplicity of guide directions, a number of copies and a number of equal proper area elements are distinct choices. A physical [blank shape measurement](shell_scale.md) could test the conversion.

**Any bare split.** Suppose an exact fixed complementary-recovery code on a partition of the unprobed holders contains the blank and the releases. The [finite identity](sector_area.md) reads \(S_A=S_{\rm logical}+\langle Z\rangle\) with both terms nonnegative. The bare blank is product across every such split and stays so, forcing \(\langle Z\rangle_0=0\). No negative change is possible, at any finite K. Multiplying a proposed area by a positive K-dependent gain does not repair this sign. This excludes using that edge term as the entire variable area contribution at fixed proper volume with a positive matter entropy slope. It leaves open a different regional algebra with a mixed vacuum restriction, an encoding entangling the blank across the cut, a changing boundary, or a separately measured geometric response. A logical bit on these two paths has not been identified with a local scalar ball.

Run from the repository root with
~~~sh
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs model.candidate_laws.reciprocal_seam_v4.openwave.row_26.test_guide_edge
~~~
