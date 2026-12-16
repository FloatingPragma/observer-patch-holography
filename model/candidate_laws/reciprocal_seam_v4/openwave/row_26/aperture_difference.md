# Is the return consistent with local signalling?

**Two spherical averages of the signed comparison recover a later clock bin.** Each sphere lies strictly outside the blank light cone. If this comparison vanishes at spacelike separation, the later bin must vanish too. This tests the proposed identification even when a regular leading front has yet to be established.

[Derivation of the averaging identity](front_average.md) · [Finite implications in Lean](ApertureDifference.lean) · [Records](aperture_difference.json) · [Calculation](aperture_difference.py) · [Checks](test_aperture_difference.py)

## 2a · What C assembles

Use the [two signed interventions](mark_tail.md) on the prepared E and D paths, with same-colour 2 and initially absent colour 3 on separate copies. C gathers tap reports from holders 1542…1545 on each path. Keep the wide signed launch, N=160, two continuing writes per sweep and the supplied label \(m=1/8+n/N\). Fix the first event at \(a=3/8\), sweep 40.

Write F for the first variation of the signed comparison in the 8π convention divided by the **receiver event gain m**. Retain the sender factor a. On a single direction the measured quantity is \(4N^2 a\,\partial_t\operatorname{Im}W\) at zero load. Project the receiver onto the nearest single sweep. Use the earlier projected stop for the kick on each fresh trial. For stops 30…39 reverse the roles and negate the imaginary result. At 40 it is zero. Include the lag-one blank subtraction on both sides. The 1,3 exchange G fixes 2. The kick \((I-i\sigma G)/\sqrt2\) preserves that occupation with phase \(\exp(-i\sigma\pi/4)\). The terminal detector counts 2 as zero. Keep all outcomes.

Choose \(p<a<b_1<b_2\) with \(m_i=(p+b_i)/2>a\), \(R_i=(b_i-p)/2\). Reconstruct the spherical mean \(\bar F_i\) at label \(m_i\) a distance \(R_i\) from the central emitter. The margin \(R_i-(m_i-a)=a-p\) is positive. For a fixed directional projection uniform solid angle gives uniform clock weight over \([p,b_i]\). Subtracting eliminates the common early part, including any contact at a,
\[
 I=\int_{b_1}^{b_2} F(s,0)\,ds=2R_2\bar F_2-2R_1\bar F_1 .
\]
This identity uses the full signed product. Discarding the reversed trials would change each mean. On independent matched copies with direction weights \(w_j\), loads \(tw_j\) and both probe amplitudes weighted by \(\sqrt{w_j}\), each first variation below scales by \(\sum_j w_j^2\). The identity itself holds for arbitrary profiles in the [linear class](front_average.md).

Use \(p=.309375,\ b_1=.621875,\ b_2=.628125\). Receiver bins are 30…79 and 30…80. The two pairs \((m_i,R_i)\) are (.465625,.15625) and (.46875,.159375), both with margin .065625.

| Probe | First mean | Second mean | Difference of totals | Direct last bin |
|---|---:|---:|---:|---:|
| 3 | −.02484757 | −.02483297 | −.000150643 | −.000150643 |
| 2 | −1.51744992 | −1.48882914 | −.000361189 | −.000361189 |

The calculation evolves both directions from the fixed insertion. An [independent contraction](paired_tide.md) meets the two marks at their midpoint. The direct bin equals the sweep-80 slope divided by 160. These are simulated expectations for one direction. The spacelike labels are assigned to assemblies of tap trials. They do not demonstrate a physical transmission outside a light cone.

## 2b · What a local propagation reading would require

Suppose the assigned events are physical and the signed comparison is a local signal response. For a smooth small perturbation the strictly spacelike margins persist, so both means and both first variations must vanish. Then I vanishes for every such later interval. This implication survives even a common rescaling of the variations before taking a limit, provided locality holds at that scale. With distributions, use smooth weights in the endpoints and emission marks supported inside the strict margins, then take small windows only for a regular interior kernel. For a weak limit in all coordinates, smear the common spatial centre too before restricting to regular timelike pairs. The measured shell and clock errors have to survive any rescaling as well.

In the [canonical conformal scalar test](sky_tide.md) on the positive-mass spherical exterior with equal responses μ, the predicted central return is \(Z=sF(s,0)=2\mu(1-r^2)/r^3\) with \(r=(s-a)/(s+a)\). Assume that description throughout the indicated compact window, including the small extension below r=1/4. Then
\[
 I/\mu=\int_{b_1}^{b_2}\frac{8a(s+a)}{(s-a)^3}\,ds
      =\left[-\frac{8as}{(s-a)^2}\right]_{b_1}^{b_2}
      =1.20032820 .
\]
This is a continuum integral over the bin. If \(|I-(2R_2\bar F_2-2R_1\bar F_1)|\le\delta\) and \(I\ge L\), at least one signed mean, \(-\bar F_1\) or \(\bar F_2\), is at least \((L-\delta)/(2R_1+2R_2)\). At zero error the required floor is **1.90151 μ**. The [Lean proof](ApertureDifference.lean) also admits separate uncertainty on each sphere.

Thus the bare return cannot simultaneously be local on these event labels and give the proposed scalar response. Contact scattering, a different identification of events, a nonlinear probe or a different propagation comparison remain possible. This calculation supplies neither a physical area measurement nor a gravitational mass.

Run `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.aperture_difference` from the repository root.
