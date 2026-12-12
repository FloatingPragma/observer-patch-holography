# Can the same observers weigh a released weak preparation?

The five path observers can agree on one electric work, three different phase rates and three different static field costs. The readings answer different questions. **None gives the three laboratory rest energies** on this preparation. There is also a failure of exact label retention with this particular detector after just one ordinary field record. A [different detector on bridges](../bridge_dressing/README.md) can preserve the labels.

Use the [five charged positions, exterior and phase convention](../independent_energy/README.md), with middle observer 1569393544. The two uppers in each sharp word are numbered locally. At each of thirteen waits the observers compare two possible words coherently after reversing their initial electric writes. They record both quadratures, with a copied word as a zero-contrast control. A wait counts the receiver's own field comparisons under the declared one-step schedule. The calculations predict probabilities on fresh compensated preparations. The archive supplies addresses, contacts and order. [Detector calculation](measure.py) · [Field and clock records](readings.json) · [Full-step test](survival.json)

## Three ways to assign a number

The balanced circuit adds four signed circulations to the same compensated tree. Both have all nine positive references, even when only six are inside the charged cut. We compare the means of the three orthogonal tags in source order. The gap fraction is the middle minus the smallest divided by the span, always sorting first.

| Reading | $u_0$ | $u_2$ | $u_4$ | Gap fraction |
|---|---:|---:|---:|---:|
| Balanced opening work | 239/72 | 239/72 | 239/72 | undefined |
| Balanced phase rate | 3.62894642 | 3.62723203 | 3.61677936 | 0.8590961 to 0.8590963 |
| Tree phase rate | 1.49380450 | 1.40328514 | 1.67595505 | 0.3319741 to 0.3319742 |
| Minimum static cost, either circuit | 0.90199 to 0.91064 | 0.89531 to 0.90299 | 0.91296 to 0.92332 | 0.0771897 to 0.7230497 |

The [laboratory comparison](../independent_energy/five.json) uses the quoted intervals for the [charged leptons](https://pdg.lbl.gov/2026/tables/rpp2026-sum-leptons.pdf), giving 0.0591876 to 0.0591937. Even allowing an unknown common offset, scale and reversal, the fractions miss. These are bounds on means. No theorem turns a mean into a sharp mass just because the same apparatus can reproduce it.

1. **Work.** With the c5 vacuum as reference, an initial electric displacement $E$ and zero magnetic displacement add $E^TE/36$ to the conserved quadratic divided by twice the action unit. This includes the circulation. The first phase divided by the step equals that excess.
2. **Clock.** Compare the return phases on the principal harmonic interpolation of each mode. The interpolation is an additional convention. It lets the observer ask how the phase would start changing between integer records. Different spectral branches need not agree on the derivative.
3. **Static cost.** Minimize squared flux with the measured divergence, using zero circulation in the minimizing field. The 996-owner graph has 93 exits. Connecting the exits to a common exterior and restricting flows to the interior bracket the answer by the [field bounds](../../../../openwave/row_13/released_field/frozen_aperture.py). Neither construction assumes the true exterior has that boundary. A free reversible field need not relax to the minimum.

For the static and clock comparisons a common set of ten word costs enters all three means. Independent intervals for the three means would discard this information. Their ordering is strict at each of the 1,024 joint corners, hence throughout the box. A ratio of affine forms with positive denominator is bounded by its corner values. Let $B$ span the five-dimensional kernel of the weak lowering map $L$. The determinant of $L\operatorname{diag}(e)B$ is affine in each individual word energy by Cauchy–Binet. Its sign is strict and constant at the corners of each box. Thus a diagonal assignment of these costs sends every nonzero vector in that kernel partly outside it. Adding a material term that preserves the kernel cannot cancel that component.

## What phase and contrast the detector can see

Write $W=CA^{-1}C^T$ for the oriented face boundaries and measured areas. The [area bound](../../../../../../../Lean/Screen/AreaWeightedFaceStep.lean) on the declared chart gives $0\le w\le9$ for its eigenvalues. Set $h=1/3$, $\kappa=18$, $\phi=2\arcsin\sqrt{w/36}$ and $\Omega=\sqrt{w(1-w/36)}$, so $\sin\phi=h\Omega$. Let $d\mu_v$ weight each mode by the squared projection of $v$. With the sign chosen for the positive first phase, the signal after $n$ records has phase $\theta_n(E_i)-\theta_n(E_j)$ and contrast $\exp(-G_n)$ where

$$
\theta_n(E)=\frac{h}{36} E^T U_{n-1}(I-W/18) E,\qquad
G_n=\frac1{36}\int\frac{1-\cos(n\phi)}{\Omega}\,d\mu_{E_i-E_j}.
$$

Here $U_{n-1}(\cos\phi)=\sin(n\phi)/\sin\phi$. Use the limiting values $n$ and zero for the two kernels at $w=0$. The formula follows by evolving each real electric displacement and recombining in its original frame. In each mode the two residual displacements are proportional, so their mutual symplectic phase vanishes. The c4 electric phase fixes the central part. The LDC implementation is pinned by digest in the receipt. See the [Collider mode calculation](https://github.com/muellerberndt/large-defect-collider/blob/main/science/pair_field/NOTES.md) and [declared assumptions](../../../../SPEC.md#declared-construction).

For 03 against 13 the balanced phase is zero at one record and **25/648 radians** at two. The predicted visibility stays above 0.28255 through record 13. The per-record phase change is bounded by 1673/648 radians, below a half turn, so the sequence can be unwrapped in the exact calculation. Copying the alternative before recombination erases the contrast. No shot count or laboratory precision is assumed.

[The chart reader](chart.py) rejects uncertain boundaries and uses 213 complete faces. For $m_j=E^TW^jE$, powers through six on each side suffice for $j\le12$. The LDC field step independently agrees at all 260 work and phase comparisons within $10^{-10}$. The chosen rate is $(1/36)\int(\phi/\sin\phi)\,d\mu_E$. Expanding in $w/36$ gives coefficients $a_0=1$, $a_{j+1}=a_j(2j+2)/(2j+3)$. The first thirteen terms are recovered exactly from the records as

$$
\sum_{j=0}^{12}\frac{a_j m_j}{36^{j+1}}
=\frac{2}{h {26\choose13}}\sum_{k=1}^{13}
\frac{(-1)^{k+1}}{k}{26\choose13-k}\theta_k.
$$

The program checks the identity over rationals at each truncation on each word. Since $w/36\le1/4$ the remaining positive tail is bounded by $a_{13}m_{12}/(3\cdot36^{13})$. Only differences of phases are observable in the two-word experiment. Common offsets cancel from all gap tests.

## Retention after one field record

All 45 different word pairs have $d^TWd>0$ for $d=E_i-E_j$. At the first step $G_1\ge g=h^2(3/8)d^TWd/72$ by the spectral bound. For word probabilities $p_i$ the failure probability of the original tag is at least $\sum_{i<j}2p_ip_j g_{ij}/(1+g_{ij})$. This gives at least 1.10%, 0.77% and 1.21% respectively in the balanced preparation. Phases can only increase this lower bound on loss.

There is a separate, stronger test of **exact** weak retention with arbitrary regular transverse wave functions. Use the same fixed tree to decode each word at both ends. Stocks are held and the full free field step runs once with no intervening exchange. Let $x$ denote the common transverse electric coordinates. The initial comparison requires $Lv(x)=0$ almost everywhere. Here the columns of $L$ label the $k$ uppers on $2k+1$ positions, and rows the remaining $k-1$ after lowering one. The common magnetic factor commutes with the comparison in this frame. The second comparison therefore requires $LD(x)v(x)=0$, with

$$
D_{ww}(x)=\exp[-i(s_w^Ts_w+2x^Ts_w)/108].
$$

Each tree segment of $s_w$ carries three times the distal lower count less its reference. Terms common to all words drop out. [The certificate](survival.py) chooses a transverse test point by applying $W$ to a finite list of seam weights. A degree-52 Taylor bound verifies the complex entries. Rounding a proposed left inverse and multiplying in Gaussian integers bounds the maximum absolute row sum of the inverse defect by $1/1000$. Thus the stacked matrix $(L,LD(x))$ stacked vertically has full column rank there. A corresponding analytic minor is nonzero almost everywhere. For example, restrict to lines through the test point. On every such line its zeros are isolated, so polar integration gives measure zero. No nonzero regular square-integrable input passes both comparisons with certainty.

The two surveyed paths at each of lengths 5, 7 and 9 give ranks 10, 35 and 126 respectively. Both seven-position stars and the relay give rank 35. The parked control leaves kernel dimensions 5, 14 and 42 at those lengths. On the first five-position path the transverse restriction has full rank four, so any fixed change of the path offsets can be absorbed by shifting the test point. On the other apertures the conclusion uses the printed references.

This result concerns certainty with the stated comparison. It supplies no uniform minimum loss for arbitrary inputs, no lifetime, and no exclusion of labels read jointly with further degrees of freedom. A [bridge pair](../bridge_clock/README.md) gives a control with exact retention.

## Replay

From the research repository root, run the following with the Collider checkout beside it. Omit the archive option for the portable camera check. Both receipts include the SHA-256 values of the two run manifests.

~~~sh
pkg=model.candidate_laws.reciprocal_seam.particles.standard_model.charged_lepton_comparison.release_energy
python3 -B -m "$pkg.measure" ../large-defect-collider --verify --archive '/Volumes/My Passport/OPH Universes/Reciprocal Seam/20261203-electric-seams-v1/observations'
python3 -B -m "$pkg.survival" ../large-defect-collider --verify
~~~
