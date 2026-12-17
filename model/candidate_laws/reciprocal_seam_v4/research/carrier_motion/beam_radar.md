# P and K distinguish a reciprocal echo shift from a change in the field step

**2a · Observer measurements.** An unreflected electric pulse at P predicts the shift in the next two samples of a reflected pulse at P and, independently, at K. Both directions agree. A second launch from P illuminates the same reflector with the same prompt signal while avoiding the disturbance of the moving charge. Its delay stays fixed. The earliest reflection in every direct comparison reaches home at local write two.

**2b · Consensus and calibration.** P can separately infer the last field step and three inverse weights, allowing all four to change at once. Their possible changes are too small to explain the observed reciprocal shifts. This identifies charge scattering on the supplied joint action. Identifying that field step with elapsed proper time, or the echo with a distance in a shared geometry, requires further measurements.

[Home means](beam_radar_returns.json) · [Reader](beam_radar.py) · [Bounds](beam_radar.json) · [Independent calculation](test_beam_radar.py) · [Finite algebra](BeamRadar.lean)

## The preparations and clocks

Use the [earlier trial without a reflector](beam_tides.md) on the [Level 202 contact map](phase_chart.json), level202-r3000, seed 2026120202, release **20261203-electric-seams-v1**, manifest SHA-256 **4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47**. The contact map is archived. All trials here are simulated follow-ups. They test no substrate persistence claim.

* P at 1549354416 and K at 1549354419 agree on the launch, reflecting port, trial signs and reading stops. At each stop only the home observer reads an electric mean on fresh copies. Keep every trial. Each observer counts its own continuing records after launch, one per complete pair of field factors. The release, order of operations, completion marks and replication across trials are supplied. The reflection needs no clock reading to be transmitted to the sender. A comparison of the two directions uses the same calibrated early steps.
* Use the [local GHI triple, vacancy V and held guards](beam_paths.md#same-contacts-distinct-histories). K is one of the guards. Transfer the [selected and remaining groups](../../openwave/row_26/blank_capacity.md), blank or [hidden signs](../../openwave/row_26/outside_words.md) at dial values \(\pm1/16\). For the [binary and ternary drives](../../openwave/row_26/two_units.md) take either sign in the G columns and [average the three slots uniformly](../../openwave/row_27/return_fringe.md#two-independent-entropy-changes). The symmetric, mixed and alternating weights change by \(\pm(5,-4,-1)/18000\) and \(\pm(-20,40,-20)/54000\) respectively. The averaging preserves those weights. The original exterior no longer interacts.
* After seven native visits, repeating GI, GH, VH, the next exchange is HG. After eight it is VH. These are separate histories. Attach the same translated coherent field with quadrature variance 9 as in the earlier trial. Launch a magnetic displacement \(\pm9h C^\top x\). Hold all charge on field write one, use the [split action](../../openwave/joint_field/ACTION.md) at the next exchange on write two and hold again on write three. The held control omits the exchange. The inspection control reads the vacancy immediately before attachment, keeping both answers.
* On the remote port \(y\) apply the same reversible reflector after each of the first two writes. With electric reading \(E_y\), it adds \(\sigma g h C^\top y E_y\) to the flux by the phase \(\exp(i\sigma g h E_y^2/(2\kappa))\), with \(\sigma=\pm1\), \(h=1/3,\ \kappa=18\). This supplied phase leaves all electric readings intact at the insertion. No intermediate electric result is written. The two signs are used on distinct copies. Here \(g\) denotes reflector strength.

Write \(p=PV,\ w=PW,\ k=IK+JK,\ j=JK\). P owns the first pair and K the second. The incidence rows on the faces are \(1-2,\ 2-0,\ 1-0,\ 6-0\), respectively. By the fixed divergence at K, \(E_k=E_{KP}+3\). The summed port uses no link in common with the ports at P. The two observers are adjacent and share a face. No macroscopic baseline is assumed.

| Trial | Launch | Reflect | Home | Use |
|---|---|---|---|---|
| P | \(p\) | \(k\) | \(p\) | Test at P |
| K | \(k\) | \(p\) | \(k\) | Reversed test at K |
| D | \(w\) | \(k\) | \(p\) | Matched launch from P |
| A | \(w\) | \(k\) | \(w\) | Second home port |
| B | \(w\) | \(j\) | \(w\) | Second reflection setting |
| C | \(w\) | \(j\) | \(p\) | Crossed return with zero prompt |

## Separate the two reflections from the direct electric signal

For each row let \(F_n\) be the mean at home at write \(n\) weighted by the product of the pilot and reflector signs, with all four choices equally represented. Let \(R=F_3/F_2\) where defined. A stable nonzero gain and an additive offset at home cancel. Gains may differ between home ports, and reflection strengths between settings.

Let \(Y_{yx}(n)\) denote the earlier signed pilot difference divided by two at the reflecting port, with the reflector off. Write \(M=h^2 C A^{-1} C^\top\) for the first two calibrated operations. Allow the last operation to use \(th\) in **both** factors and inverse-area multipliers \(\gamma_i\). Put \(u_i=t\gamma_i\) and \(N=h^2 C\operatorname{diag}(u_i/A_i)C^\top\). Only faces \(0,1,2\) of the home ports enter the estimates.

The first reflector commutes with the entire next electric and exchange factor. Its electric links differ from the moving contact and the exchange translates only the latter. Consequently its sign cannot change the integrated or endpoint current. The third write has no exchange. A term with two reflections is even in the reflector sign, as is the direct signal. Reversal removes both. The first reflection yields \(M_{zy}\) at the first return and \( (M+N-tNM)_{zy}\) at the second, where \(z\) is the home tap. The second reflection adds \(N_{zy}\) at the second return. Thus in calibrated electric units
\[
 F_1=0,\qquad F_2/g=M_{zy}Y_{yx}(1),\qquad
 F_3/g=(M+N-tNM)_{zy}Y_{yx}(1)+N_{zy}Y_{yx}(2).
\]
These identities hold at finite pilot and mirror strengths. They use the stipulated pilot translation independent of the charge branch.

For all six rows \(Y_{yx}(1)=1\). At the moving link the pilot on \(w\) has zero electric displacement on either history. The [commutation argument](beam_tides.md#the-area-comparison-needs-no-knowledge-of-the-source-amplitude) therefore makes the second signed responses on \(k,j\) equal to their held values \(11/9,29/24\). The pilots on \(p,k\) both give displacement one at the moving link. The integrated current contributes the same increment to the opposite port and the home P reading. Consequently
\[
 \boxed{ R_P=R_K=R_D+u_1 L },\qquad
 L=Y_{pp}(2)-Y^{\rm held}_{pp}(2).
\]
The earlier unreflected P measurements determine \(L\) before either reflected test. The first return equals \(g/9\) for P, K, D, A and B. It vanishes on C.

## Four local ratios give a step independently of the source

Use only the four \(w\) launches. Define
\[
 a=R_A-1,\quad b=R_D-1,\quad c=R_B-1,\quad
 d=\frac{F_3^C F_2^A}{F_2^D F_2^B}.
\]
The last product cancels both relative detector and relative reflector gains, assuming those gains remain fixed across the indicated copies. To check the coefficients, \(C^\top C A^{-1}C^\top y\) restricted to faces \(0,1,2\) equals \((-7,7,0)\) for \(k\) and \((-49/8,13/16,1)\) for \(j\). Substitution gives
\[
 9(a,b)=(20-7t)(u_0,u_1),\quad
 c=53u_0/24-t(49u_0/8+u_2)/9,\quad
 d=t(u_2-13u_1/16)/9.
\]
Add \(c+d\) to eliminate \(u_2\). Then
\[
 t=\frac{20(c+d)-159a/8}{7(c+d)-49a/8-13b/16},\qquad
 u_2=9d/t+13u_1/16 .
\]
The first denominator is \(1/24\) at the reference. The other required denominators include \(20-7t\) and \(t\). The reader rejects intervals crossing zero at any division. The assumed relation between the two factors is essential. Independent durations on those factors allow a change of the magnetic duration to be compensated exactly by scaling every final area. Even a well-resolved \(t\) does not alone calibrate proper time.

| Trial | Recovered \(t\) | Recovered \((\gamma_0,\gamma_1,\gamma_2)\) |
|---|---:|---|
| Every source and matched hold or inspection | 1 | \(1,1,1\) |
| Reflector strengths doubled on \(k,p\), tripled on \(j\) | 1 | \(1,1,1\) |
| Changed step | \(31/32\) | \(1,1,1\) |
| Changed final shear | 1 | \(1,1+2^{-20},1\) |
| Both changed | \(33/32\) | \(17/16,15/16,9/8\) |

The last three are deliberately altered propagation controls, outside the tested action. With errors at most \(10^{-12}\) per home mean, the intervals stay within \(4.7\,10^{-8}\) of the table for \(t\) and \(7.8\,10^{-8}\) for each multiplier. These are sensitivity allowances on simulated means. The independent recurrence checks all 2,304 means using permutation histories and complex Gaussian moments.

## What the phase shift measures

The negative phase derivative at zero frequency of \(F_2 e^{-2i\omega}+F_3 e^{-3i\omega}\) is \(D=2+R/(1+R)\) in local writes. It uses just those two samples. A comparison of two source arms has \(\Delta D=\Delta R/[(1+R_+)(1+R_-)]\). This quantity is a pulse shape statistic. A first arrival, a complete impulse response and a proper radar range are distinct readings.

| Difference | \(D_P\) change on HG | \(D_P\) change on VH |
|---|---:|---:|
| Selected minus remaining | \(-2.8345\,10^{-8}\) | \(-4.7607\,10^{-8}\) |
| Hidden \((+) - (-)\) | 0 | \(+2.7356\,10^{-8}\) |
| Same with vacancy inspection | 0 | 0 |
| Binary \((+) - (-)\) | \(+3.3788\,10^{-9}\) | \(+3.4275\,10^{-9}\) |
| Ternary \((+) - (-)\) | \(-1.8896\,10^{-10}\) | \(-3.1738\,10^{-10}\) |

K agrees in the reversed trial within \(3.1\,10^{-11}\) writes per contrast. The intervals for the matched \(w\) launch all contain zero. The unreflected hidden contrast on VH predicts \(\Delta R_P=\Delta R_K=3.24564\,10^{-7}\) with the earlier \(10^{-10}\) allowance per mean. The reader also checks the earlier predictions on the group and inspection comparisons. The binary and ternary settings are new.

**Can changed propagation alone fit?** Allow a common charge contribution \(L\) across a pair. Its magnitude must be below \(2.6\,10^{-5}\) by the observed \(R_P-R_D\) and the independently inferred \(u_1\). The source intervals imply \(|\Delta u_1|<2.51\,10^{-7}\) and \(|\Delta R_D|<6.3\,10^{-11}\). Thus \(|\Delta R_P|<7\,10^{-11}\). The smallest resolved contrast exceeds \(2.17\,10^{-9}\). A source-dependent matter response is required in this family even allowing the last step and three weights to move. A charge response at fixed propagation fits all the trials on the unaltered operation.

Both [entropy changes](../../openwave/row_26/two_units.md) are positive. Each ratio is affine in those prepared probabilities and the delay is strictly increasing in its ratio here. The opposite signs therefore persist at first order. Neither delay, nor any differentiable increasing combination of the two histories with nonzero gradient, supplies the required common-sign area response at fixed proper volume with an entropy-neutral rim. The original nine-holder source, the transferred triple and the [physical survey](../../openwave/row_26/one_threshold.md) must still be linked. The next comparison needs a calibrated free return on that identified region and an independent local clock standard at the same cuts, with the volume correction measured. The present procedure tests the late-step propagation family and its charge contamination. Other clocks, earlier changes to the pilot, and different proper-area reconstructions remain possible.

## Replay from the research checkout

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.research.carrier_motion
k=model/candidate_laws/reciprocal_seam_v4/research/carrier_motion
.venv/bin/python -B ../large-defect-collider/science/paired_space/beam_radar_returns.py --rer . --verify
.venv/bin/python -B -m "$m.beam_radar" | cmp - "$k/beam_radar.json"
.venv/bin/python -B -m pytest -q -p no:cacheprovider "$k/test_beam_radar.py"
(cd Lean && lake env lean "../$k/BeamRadar.lean")
~~~
