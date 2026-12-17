# Two received tags, one calibrated radial return, three predictions

**2a · Observer measurements and effective quantum fields.** The signed pulse is measurable. A protocol that starts afresh at its centre and keeps only relative times misses a change in that measured source. A late colour reply also fails a two-rim test for a change in light propagation. Both statements concern the prepared v4 guides.

**2b · Emergent consensus universe.** Under the [two homogeneous responses](../../openwave/row_26/sky_clock.md), Middle and Outer need two reply frequencies apiece and Middle's signed return from Inner. These determine the two gains and Middle's clock drift. The third frequencies, the return from Outer and the volume of the fixed shell are predictions. The physical rims and this form of the response are inputs to test.

[Calculation](beam_rim.py) · [Result](beam_rim.json) · [Ray and volume checks](test_beam_rim.py) · [Lean identities](BeamRim.lean)

## Which source record is necessary?

Use the [signed E,D guides](../../openwave/row_26/six_marks.md) at 960 sweeps per supplied comparison unit, width 1/80, 3088 holders per path, centre 360. Keep C's two sign pairs at the same sampled clock label and the weight from that label. The [five-radius estimates](../../openwave/row_26/sky_clock.json) at epoch 1/2 give the following energies per unit load. The centred result also agrees with the independent [sweep current](../../openwave/row_26/mark_echo.md). These are ideal frequencies from prepared follow-ups. There are no archive trials or new simulations here.

| Centre in sweeps | Measured energy | Predicted inter-rim contrast | Predicted fractional radar difference |
|---:|---:|---:|---:|
| 330 | 12.94893 | −.0142312 | −4.80681 |
| 360 | 13.81219 | −.0151799 | −5.12726 |
| 390 | 14.67546 | −.0161287 | −5.44772 |

Only the first two columns are source data. The last two supply equal responses and an area coefficient of one, for an instrument test. They are the slopes defined below.

**A finite restriction.** Translate all insertion labels \(k\) together with the interrogation centre \(c\) by \(b=\pm30\) sweeps. Every preparation factor on E and D uses the identical power of the sweep operator, since \((c+b)-(k+b)=c-k\). The envelope, phase, norm, exterior and sign law agree. Start with identical apparatus records, no clock label from before the translated centre, and identical settings conditional on relative ticks and previous outcomes. The first conditional probabilities agree. After each common outcome the same instrument acts, so induction gives the same probabilities for every history, including adaptive comparisons. This holds at every load, so it also holds for response slopes.

By symmetry of the compact launch the weighted moment is its centre label times the same total pulse cost. The measured late-to-early ratio is \(17/15\). If both responses scale with that moment, so must both clock-independent contrasts in the table. Equality under translation forces both to vanish, hence both gains vanish. This excludes any nonzero response of this form read **only** from the translated relative histories. It leaves measurements at fixed source-clock marks, apparatus retaining earlier labels, outside influences and different response laws open. Carrying the measured source into a formula by hand would leave the independent geometric comparison open.

## What to measure

Use a stationary spherical reference with fixed **areal** radii \(u=1/4,w=3/8,v=1/2\) at Inner, Middle and Outer. Set \(h_r=q_r^2=1-r^2,\ C_r=1/(rh_r)\). Assume a common metric \(-N^2d\tau^2+dr^2/F+r^2d\Omega^2\), blank \(N=q,F=h\), and only the two first variations
\[
 n_r=\delta\log N=A(C_w-C_r),\qquad
 M_r=-r\,\delta F/2=B+(A-B)r^2.
\]
A and B include the measured source. They may disagree, vanish or have either sign. An independently fixed physical area coefficient \(\eta\) is needed to test \(A=B=E/(4\eta)\).

* Middle emits two tags a fixed displayed interval \(4zq_w\) apart, \(z=.01\). Middle and Outer use their local tag spacing as a deadline unit. For Middle this is the emission spacing. Record a first direct reciprocal reply from an independent uniform respondent on the same rim by one, two and three units. Correct service delays and retain misses. Use matched trials with unchanged coverage. Let \(X_{jr}\) be the difference of log probability slopes between deadlines j and one.
* On fresh copies Middle measures returns from identified Inner and Outer stations. Sign the corrected half trip negative inwards, divide by \(q_w\) and take its slope \(Y_r\). Verify the clock rate independently when possible. Assume one fractional display rate slope d at Middle over the comparisons. The receiver's gain cancels within local intervals. A separate log efficiency slope \(G_r\) per rim must be common to its deadlines. Additive delays, angular bias or window-dependent losses require other controls.
* The [empty paths](../../openwave/row_27/pulse_window.md) fit even for the translated source. Start the tag and Outer ranging trials at blank chart label −.195 and the Inner trials at −.16. Their last stops are .12008, .11515 and .11763 respectively. Throughout the three paths \( .01<m-|X|<.45625,\ .54375<m+|X|<.99\) by the corner bounds in the receipt. This uses the supplied increasing chart, negligible service overhead and small variations. The chart coordinates schedule copies. Elapsed time is read locally.

## Exact inversion on this family

Write \(U=(A+B)/2,\ S=AC_w-d,\ W(z)=z\coth z\), and
\[
 H_r(z)=4/r-4\operatorname{atanh}(\tanh z/r)/\tanh z .
\]
The [proper-deadline kernel](../../openwave/row_26/three_deadlines.py) per unit equal response has log slope \(K=H_r+2C_r(W-1)\). To integrate the kernel, put \(s^2=1-h_r\cosh^2z,\ y=\sinh l\), with l the blank optical distance from the chord minimum. The primitive before subtracting the home price is \(y\sqrt{y^2+s^2}/(1-s^2)+2\operatorname{arsinh}(y/s)-y/\sqrt{y^2+s^2}\). Subtract \(zC_r\) and multiply by \(-2\coth z\). The received spacing adds \(2W(n_r-d)\) to the proper-deadline law. Thus the full slope at each argument is
\[
 UK+(A-B)C_r(W-1)+2W(n_r-d)+G_r
 =U H_r+2WS-2AC_r+G_r.
\]
Differences \(\Delta_j\) between arguments \(jz\) and z give \(X_{jr}=U\Delta_j H_r+2S\Delta_jW\). The expansion
\[
 H_r(z)=-4\sum_{k\ge1}\frac{\tanh^{2k}z}{(2k+1)r^{2k+1}}
\]
makes \(\Delta_j H_w-\Delta_j H_v\) strictly negative and decreasing for j above one. Thus \(X_{2w}-X_{2v}\) determines U, and strict increase of W determines S. Even all these rates admit \(A\mapsto A+e,\ B\mapsto B-e,\ d\mapsto d+eC_w,\ G_r\mapsto G_r+2eC_r\).

Put \(x_r=\operatorname{atanh}r-\operatorname{atanh}w\). Integrating \(dr/(N\sqrt F)\) and adding the display change yields
\[
 Y_r=2U\log\frac{r q_w}{w q_r}-S x_r+A(h_r^{-1}-h_w^{-1}).
\]
Inner's coefficient of A is nonzero, breaking the ambiguity. An independent d would instead give \(A=(S+d)/C_w\) and reserve both radial returns. Alternatively the fractional difference \(Y_v/x_v-Y_u/x_u=-1.8805744U+.3957232A\) cancels S. Its A coefficient is positive because \(d(h^{-1})/dx=2r/h\) increases. This proves the two clock-independent contrasts in the table suffice. This second inversion uses both radial results and cannot reserve the Outer return.

The [volume score](../../openwave/row_26/mark_volume.md) uses changing radar limits. At each blank address put \(J=Y-dx\). The fractional lapse change there is \(n+rJ\), and the fractional short-gate change is \(2(n+J/r)\). The selected integral is
\[
 \int_u^v \frac{r^2}{q}[3(n+rJ)-2(n+J/r)]\,dr
 +[r^2 qJ]_u^v
 =(1/q_v-1/q_u)[(1-p)A+pB],\quad p=q_u q_v .
\]
This equals the direct variation of the proper volume divided by \(4\pi\). It changes under the ambiguity since \(p\ne1/2\). The [geodesic release](../../openwave/row_26/mark_geometry.md) strength is \(A+2(B-A)r^2\) if bodies follow this same metric. General spherical variations outside the two-response family require more data.

## Held predictions and the colour control

On the supplied centred equal-response geometry with \(d=.13\), Inner gives −1.96612. The predicted Outer result is +1.40132 and the third contrasts are −.064453 and −.023872. Independent ray integration checks all three windows. The volume slope divided by \(4\pi\) is .420944, with .416919 from the endpoint motion. For \(A=.43,B=-.2\) the selected volume slope is −.011980 while freezing the blank limits gives +.001743.

Use the [D1545 return receipt](../../openwave/row_26/mark_returns.json) and [matched prompt correction](../../openwave/row_26/mark_returns.md). At the pulse centre at most 12 sweeps spread the four taps across D1518…1569. Translate the detector by 96 homes to D1641 with the same parity. Its entire past D1630…1653 misses that support. The untouched E partner and locality give the blank response on every such trial. Use these as **mock** rims. Supply the cumulative distance lottery \(\sinh^2(jz)/\sinh^2(4z)\), rescaled by \((q_r\sinh(4z)/r)^2\) to match the geometric blank after correcting known losses. A common thinning factor leaves log contrasts unchanged. Local guide spacing is two writes. No physical tag transfer between these homes is established.

Prompt alone gives zero slopes. At distance one also accepting a missed prompt's first reply at elapsed five adds the same positive probability to windows two and three. Its ratio of third to second inter-rim contrasts is \(\sinh^2(2z)/\sinh^2(3z)=.44437\). The series requires a ratio above one for any nonzero U, here 2.67331. The reading fails for either sign of coupling. Taking the fixed prompt slots as zero radial shifts also predicts −.068854 at Outer where the slot has zero shift. These slots are a timing control only. The decisive next measurement is a pair of fixed-label comparisons on independently surveyed rims with calibrated direct returns.

**Precision.** For an absolute error at most ε per input contrast or signed slope, the primary inversion costs at most 455ε, 12286ε and 13386ε in U, S and A. Including held readings, residual bounds are 3.684ε and 3.667ε for the third contrasts and 690.86ε for Outer. These are absolute row sums at fixed design. For the alternative using two differences with error at most ε each, the bounds are 1084ε and 629ε in A and B. No finite-shot precision, nonlinear remainder or calibration tolerance is claimed.

## Replay from the repository root

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.research.carrier_motion
k=model/candidate_laws/reciprocal_seam_v4/research/carrier_motion
.venv/bin/python -B -W error -m "$m.beam_rim" | cmp - "$k/beam_rim.json"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider "$k/test_beam_rim.py"
(cd Lean && lake env lean -DwarningAsError=true "../$k/BeamRim.lean")
~~~

Lean checks the algebraic implications including uniqueness, rate ambiguity, the opposite ordering of the late reply and the translation identities. The optical integrals, physical assumptions and observation protocols remain separate.
