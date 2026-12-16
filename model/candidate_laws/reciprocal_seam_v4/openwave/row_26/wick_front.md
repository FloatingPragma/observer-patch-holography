# Four appointments distinguish delay from a stronger pulse

**A nonlinear field detector can give an apparent time advance even when the travel time stays fixed.** The four readings below detect a prescribed shift exactly to first order and reject all three amplitude changes of the blank profile. With a smooth coherent excitation the apparent advance falls by about 97% when the timing width is divided by four. A change in the relative clock origin still passes the one-way test.

[Predictions](wick_front.json) · [Calculation](wick_front.py) · [Independent spectral checks](test_wick_front.py) · [Finite timing proof](WickFront.lean) · [Square response algebra](SquareTransfer.lean) · [Different linear guide experiment](front_average.md)

## 2a · Which part of the field response can change?

Use the transverse electric comparison from the planar flight calculation in the [spacetime construction](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex). L makes a signed, unselected kick. R or S records the change in its mean. Compare the same filtered field X and the vacuum-subtracted square \(O={:X^2:}/\sqrt2\) on separate copies. Each observer uses its own calibrated intervals. Write \(K_1=i\langle[X_R,X_L]\rangle,\ K_2=i\langle[O_R,O_L]\rangle\) with R denoting either receiver. Require linear free propagation **between** these two observations, giving a scalar commutator. Then
\[
 K_2=K_1\langle X_R X_L+X_L X_R\rangle .
\]
Indeed \([x^2,y^2]=2[x,y]\,(xy+yx)\) when the bracket commutes with both operands. [Lean checks this identity](SquareTransfer.lean) in a ring. For unbounded fields use a common invariant domain at fixed smearing. The preparation need not be Gaussian. A source switched off before the comparison can change the symmetric product even while the linear transfer stays fixed. This gives a control with two independently measurable inputs. When the detector integrates local squares, apply the identity at each insertion pair **before** integration.

In the regular planar limit normalize the transverse derivative at equal orientation to give
\[
 W=\langle X_R X_L\rangle_0=[\rho^2-(T-i0)^2]^{-3/2}
\]
at separation ρ and delay T. This follows by one transverse derivative at each end of the normalized planar scalar kernel \([\rho^2+y^2-(T-i0)^2]^{-1/2}\) at y=0. For a coherent displacement of mean \(\sqrt t f\), subtracting the blank from the square response gives \(-4t f_R f_L\operatorname{Im}W\). Reversing one mean reverses the term. Reversing both preserves it. The blank square response is \(-2\operatorname{Im}W^2\) by the two Gaussian contractions. At T>0 this equals \(\pi\delta''(T^2-\rho^2)\), by differentiating the simple pole twice. The added term has a weaker singularity. Shifting the leading front would require a third derivative of a delta function.

Here the coherently driven patch is selected separately. If only \(O(\sqrt K)\) of K independent patches are driven with bounded change at fixed resolution, weights \(1/\sqrt K\) on both probes leave an \(O(1/\sqrt K)\) change. That signed ensemble recovers the blank flight. Take the field limit at fixed smoothing before narrowing the aperture. [An active charge during the comparison](live_pilot.md) is a different experiment under a proposed action.

## Four local readings

Use six normalized box convolutions of width h at each end. Their combined profile is \(c_h(s)=c(s/h)/h\), with c the centred twelve-box convolution of unit width. All windows here are at positive delay. The blank response at \(s=T-\rho\) is
\[
 K_0(s)=\frac{\pi}{8}\left(\frac{3c_h}{\rho^5}
             +\frac{3c_h'}{\rho^4}+\frac{c_h''}{\rho^3}\right)(s).
\]
It follows by applying \(\tfrac12\partial_{\rho^2}^2\) to \(\pi c_h(T-\rho)/\rho\). The blank travel time, clock offsets and detector gain have been calibrated separately. Keep the four appointments \(s=\pm h,\pm2h\) fixed under drive.

Write \(d_j=c'(j)\), \(e_j=c'''(j)\), \(\Delta=d_1 e_2-d_2 e_1=186989/2592000\). Take the two scaled odd differences of the measured slopes
\[
 y_j=\frac{8\rho^3 h^4}{\pi}
       \frac{\delta K(jh)-\delta K(-jh)}2,\qquad
 \widehat\tau=\frac{d_2 y_1-d_1 y_2}{\Delta}.
\]
For a common delay slope τ, arbitrary changes of the three coefficients give \(y_j=a d_j-\tau e_j\). This follows by differentiating the translated template. Thus \(\widehat\tau=\tau\). All four weights are nonzero. The three amplitude columns are independent on these four appointments, so removing any one loses identifiability with these independent nuisances. For errors \(\epsilon_j\) on the two scaled differences, the [finite proof](WickFront.lean) bounds the error by \((|d_2|\epsilon_1+|d_1|\epsilon_2)/|\Delta|\). A raw error per slope of ε costs at most \(12.281\,\rho^3 h^4\epsilon\) in these calibrated units.

## 2b · A control that can imitate a delay

Use the unit plateau \(f_L=f_R=1\) over the two measurement windows. This is a prescribed smooth field comparison. It can be localized by taking smooth initial data equal to the transverse linear profile over the past domains needed for the measurements. No static mass or matched spherical geometry is assumed. Convolve \(-4\operatorname{Im}W\) by differentiating \(2\Theta(T-\rho)/\sqrt{T^2-\rho^2}\) with \(-2\partial_\rho/\rho\) at fixed T. This retains the contact contribution that an ordinary integral of the interior tail would miss. Scaling \(T-\rho\) by h gives \(O(h^{-3/2})\) per sample and an apparent shift of \(O(h^{5/2})\).

| Receiver | ρ | h=1/8 | h=1/16 | h=1/32 |
|---|---:|---:|---:|---:|
| R | 3.25 | −.041404 | −.007512 | −.001346 |
| S | 4 | −.057083 | −.010308 | −.001842 |
| Imposed unit delay, either | | 1 | 1 | 1 |
| Uniform gain change, either | | 0 | 0 | 0 |

The independent sine integrations use the single-leg spectrum \(E J_1(E\rho)/\rho\) and the twice-differentiated blank spectrum, with a test tolerance of \(2\,10^{-10}\) on the samples. A fractional width drift gives \(-(3129755/951944)h^2/\rho\) per unit drift. A rigid clock offset is exactly degenerate with delay. If travel is reciprocal, opposite scans give travel plus or minus the lead. Their average cancels the lead. A response of local clock rates or apparatus latency requires its own control.

These are calculations on a supplied planar limit. Establishing [the same physical clock and travel response](crossed_tags.md) on the independently weighed spherical pulse remains open. The planar distances here use different units from the unit-horizon spherical test.

Run `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.wick_front` from the repository root.
