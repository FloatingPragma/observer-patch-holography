# A and C predict a change of reply time at fixed P and K ports

**2a · Measured source and held-out timing.** On separate copies, A and C each predict that P will wait .00029774 fewer writes on average for a reply from K on the selected preparation than on the remaining one. Reversing the pilot reverses the change. A and C use the frequencies of four earlier electric answers. They need no return data. The change survives in smaller matched preparations.

**2b · Propagation and clocks.** The first field sample crosses K's detector threshold more often on one preparation. On the other, K more often answers at the next opportunity. Subtract that difference and P's corrected time stays at two writes. A local electrical reference at K independently bounds the first transmission gain and distinguishes a changed detector threshold. The comparison supplies no physical radius or calibrated light path.

[New trial counts](beam_source_returns.json) · [Earlier source counts](beam_parity.json) · [Reader](beam_source.py) · [Results](beam_source.json) · [Independent checks](test_beam_source.py) · [Lean identities](BeamSource.lean)

## Fixed settings and measurements

Use the [earlier electric measurement](beam_field.md#eight-contacts-and-the-entropy-comparison) and [timed reply](beam_gate.md) on release **20261203-electric-seams-v1**, Level 202, level202-r3000, seed 2026120202, manifest SHA-256 **4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47**. The archive supplies the contacts. The preparations, detectors, field action and timing tests are simulated follow-ups. There is no persistence test here.

* A at 1549354394 and C at 1549365838 each estimate the probabilities \(q_0,\ldots,q_3\) of a vacancy at V, H, G or I by the earlier stopped electric trial. Use the seventh and eighth stops of the same native GI, GH, VH release. The [parity comparison](beam_parity_score.json) at G distinguishes selected and remaining groups with identical pair readings. It also supplies the [four smaller variations](../../openwave/row_26/matched_sources.md). Only the local GHI preparation transfers. No earlier colour or vacancy measurement is made on the timing copy.
* Attach the same coherent field on fresh copies. Hold charges on the first field write. Allow HG after seven prior contacts or VH after eight on the second write. Hold on the third. These are different histories. P at 1549354416 sends on \(w=PW\) and K at 1549354419 uses \(k=IK+JK\) for both receipt and reply. A signed pilot of amplitude \(a=576\) adds \(\pm9ha C^\top w\) to the flux, with \(h=1/3\). Pulse sizes and the [split action](../../openwave/joint_field/ACTION.md) are supplied.
* At K take \(E_k-2\) with the [Gaussian pointer](beam_gate.md#how-the-count-errors-are-controlled) of width 2. Check at writes one and two. At the first magnitude reaching \(a\), send the detected sign times an independent private sign at amplitude \(10a\) on \(k\). The reply occurs before the next field operation. Read both apertures even when K already replied. At P retain the opening reading and the first three samples on \(w\). Test for the matching sign at magnitude \(5a\), identifying the private sign afterwards. A missing or wrong reply counts as a failure. Capping at three assigns three to every trial without a correct answer by two.
* On matched clock copies P reads its [bridge](clock_triangle.md) at all four marks. Each observed gap is consistent with one passive advance. The reader rejects a skipped mark. One advance is in [.0084267,.0084294] modular units. Phase estimates have the earlier \(2.5\,10^{-7}\) allowance per frequency. The receipt counts elapsed local records at the apertures. Repeated appointments, one passive advance per pair of field factors and no additional service delay are supplied. A change in a mean count below one tick is a change in the frequency of the two slots.

## Derive the time from the earlier electric readings

In electric pilot units the first transfer from \(w\) to \(k\) is one. The two link combinations share only face 0. For initial vacancy index \(l=0,1,2,3\) the K meter at write one has mean \(\pm a-l/9\) after the guard subtraction. Each successive change in the incoming charge sector adds a link with unit overlap on face 1 at K. If \(M=h^2 C A^{-1}C^\top\), its noise variance is
\[
 9\|C^\top(I-M)k\|^2+\|A^{-1}C^\top k\|^2
 +4+(13.5\, k^\top M w)^2=115/12.
\]
The last term is the kick from P's opening detector. No charge sector is measured on that copy. The electric readout before exchange is diagonal on those alternatives, so its law is their mixture.

Write \(p_+,p_-\) for the correct first sign probabilities at K. With \(\Phi_{\rm N}\) the normal distribution function,
\[
 p_+=\sum_l q_l\Phi_{\rm N}(-l/(9\sqrt{115/12})),\qquad
 p_-=1-p_+.
\]
The [previous timing identity](beam_gate.md#why-the-first-timing-is-independent-of-the-moving-charge) gives zero active exchange contribution at P through two. Before two the direct signal is at most \(2a\). At two it has magnitude \(22a/9\) plus a residual below one, while a reply contributes \(10a\) if sent. Every P decision through two has margin over 1000 at variance below 44 on the prescribed response branch. Bound probabilities on each fixed reply branch before restricting to the records that select it. The chance of disagreement between a correct first K answer and a correct receipt by two is below \(10^{-30}\).

Therefore the expected capped time is \(3-p_\pm\) within \(10^{-30}\) writes. The exact record identity for the early home and relay indicators \(Y,X\) is
\[
 (3-Y)-(1-X)=2+X-Y.
\]
There is no conditioning on receipt. The additional wait at K explains the change. At fixed calibrated operation the sum of the two mean times is five within twice the error.

## Independent predictions and observations

The entries below multiply changes in expected capped P writes by \(10^6\). Compare the higher and lower settings after eight native contacts. The final two columns use K's measured first probabilities and the proved implication to P.

| Preparation difference | A predicts positive | C predicts positive | Positive pilot | Negative pilot |
|---|---:|---:|---:|---:|
| Selected minus remaining | −297.744 | −297.745 | −297.680 | +297.741 |
| Both groups equally | −3.587 | −3.582 | −3.581 | +3.599 |
| Opposite groups | −1.655 | −1.654 | −1.606 | +1.565 |
| GHI only | −2.262 | −2.264 | −2.281 | +2.192 |
| BFA only | −.003 | −.005 | +.045 | −.061 |
| Exchange signs | +23.754 | +23.755 | +23.773 | −23.738 |

After seven contacts the selected and remaining contrast is zero within error. The exchange contrast remains visible, at +13.030 in the same units. This tests which incoming charge distribution the timing reads.

The earlier error \(6\,10^{-7}\) per vacancy frequency costs at most \(5.15\,10^{-8}\) per forecast after subtracting \(1/2\) from all coefficients. The new \(2^{48}\) binomial trials **at K** per setting and sign use \(2.5\,10^{-7}\) per probability. The combined allowance on a table comparison is \(6.04\,10^{-7}\) writes before display rounding. The new simultaneous sampling bound is \(1.35\,10^{-13}\) by Hoeffding over 128 rates. No such sample size or physical precision is presumed for the archive.

The separate 16,384 joint trials at each setting and sign check the two timing slots and retain every failure. In these samples every first or second K response corresponds to the respective second or third P sample. Only the second K and third P readings use a held continuation in this calculation. They are unnecessary for the capped forecast. For the active continuation, use the [spectral projection bound](beam_gate.md#how-the-count-errors-are-controlled) on the branch without a first reply. The K mean at two clears the threshold by over 125 at variance below 33. Its operator correction is bounded by \(1/9\). For the corresponding P answer at three use margin 1400, variance below 58 including K's second pointer, and correction \(1/162\). Splitting the tails at 60 and 1000 bounds the combined error by .00000344 per trial. These small joint checks alone have insufficient resolution for the table.

## An independent propagation comparison

Let \(F\) be the distribution function of K's incident background including meter noise. For first transfer gain \(g\) and detector threshold \(\theta\) the two correct first frequencies sum to
\[
 1+F(d)-F(-d),\qquad d=ag-\theta .
\]
Repeat on separate copies without P's launch, keeping its opening probe. At K immediately before reading, apply a magnetic phase \(\exp(\mp i a k^\top C\Phi/(2\kappa))\) with \(\kappa=18\). Its electric displacement is \(\pm a CC^\top k/2\). Because \(\|C^\top k\|^2=2\) this moves K's reading by \(\pm a\). This calibrated local control is supplied. It bypasses propagation, so \(d=a-\theta\). The difference of the sums has exactly the sign of \(g-1\) whenever \(F\) is continuous and strictly increasing over the relevant range. For fixed background and threshold, changing only the gain moves the two correct first rates in the same direction. The observed opposite timing signs exclude that explanation even before the local control. Both \(F\) and the threshold may change with preparation. They must match between the remote and local trials of that preparation.

For the tested means of magnitude below .34, standard deviations in [3.09,3.10] and \(|a-\theta|\le.001\), the density is in [.127,.130] for arguments within .002 of zero. A sum difference smaller than \(.002\times.127\) confines \(a|g-1|\) below .001 by monotonicity. Divide by twice the density bounds and \(a\) to get the reported intervals. Every unaltered source gives \(|g-1|<8.1\,10^{-9}\) including sampling error. Multiplying the first inverse weight of face 0 by \(1\pm2^{-20}\) resolves both signs. The receipt calls these two interventions `faster` and `slower`. They vary one shear coefficient. No propagation speed is assigned. Lowering just the threshold by the fraction \(2^{-20}\) mimics the positive control on remote frequencies. The local comparison correctly retains unit transfer. These controls are outside the source variation.

The measured quantity is the first impulse coefficient \(9h_{\rm launch}h_1/A_0\) on the common face relative to the local standard. A compensated change of field step and face area stays invisible to this coefficient. Sign-dependent gain, a changed launch calibration, unobserved service time or a sub-aperture delay would need new controls. The [physical survey](../../openwave/row_26/mark_profile.md) also requires an identified direct light path and a common source, stress and angular rim. The GHI triple and the prepared scalar pulse remain separate.

## Replay from the research checkout

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.research.carrier_motion
k=model/candidate_laws/reciprocal_seam_v4/research/carrier_motion
.venv/bin/python -B ../large-defect-collider/science/paired_space/beam_source_returns.py --rer . --verify
.venv/bin/python -B -m "$m.beam_source" | cmp - "$k/beam_source.json"
.venv/bin/python -B -m pytest -q -p no:cacheprovider "$k/test_beam_source.py"
(cd Lean && lake env lean "../$k/BeamSource.lean")
~~~
