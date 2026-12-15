# Did the tag arrive late, or did the background change?

**H's threshold rate changes by 1.035 percentage points on the two colour groups. The transported signal shifts every electric outcome by exactly the same amount on both groups.** A frequency comparison at H and a separate one at R recover the same prompt fraction, even with different unknown gains. R's next record distinguishes a one-write delay from a missing launch.

[Predictions](shifted_tag.json) · [Calculation](shifted_tag.py) · [Direct checks](test_shifted_tag.py) · [Earlier two-pulse cancellation](incident_delay.md)

## 2a · Put a tag through the charge experiment

Use the [registered fork](aperture_clock.md) on Level 202, radius 3000, release 20261203-electric-seams-v1, seed 2026120202, manifest SHA-256 4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47. The ports are archived. These trials are simulated follow-ups with supplied preparation, field pulses, alignment, storage and handoffs. Each receiver counts local field writes including waits. Use a fresh copy per terminal reading.

Take both [parity groups](../row_26/blank_capacity.md), retaining all attempts. Transfer the GHI triple to its own sites with V vacant as in [the four-place release](face_scale.md). Park one lower at each of 1549354419, 1549354381 and 1549354374. Each has three separate positive neighbours including respectively I, G and H. Assign one electric unit inward on each of the nine links and zero elsewhere. This is a gradient with the required divergences and zero face curl. Start with zero magnetic flux.

1. Hold matter. Choose a common sign +, − or off. Add 216 signed units of face flux along P8 before write 1 and 12 along P2 plus 240 along J2 before write 2. P is 1549354416 and J is 1549354417. These are [oriented face differences](angular_ports.md) and sum to zero across faces. The large kicks are supplied.
2. Pause the field after write 2. Run three repetitions of IG, GH, HV unmonitored. The [tree law](../../SPEC.md) includes idle electric prices. Hold the terminal charge and carry all electric changes to field write 3, keeping the stored magnetic flux. This permits sharp recording and repreparation. It gives no elapsed proper time across the pause.
3. As controls delay the **whole train** one field write on an independently sampled quarter of copies, or omit it on that quarter. Keep the matter schedule fixed. On delayed trials the second kick precedes write 3 after the release. Use no controller flag in decoding.

| Electric shift per positive prompt tag | Write 1 | Write 2 | Write 3 |
|---|---:|---:|---:|
| H (1549354375) port 0 | 0 | 0 | −41/6 |
| H port 8 | 0 | 0 | 14 |
| R (1549365868) port 10 | 0 | −4 | −130/9 |

For seam by face incidence C, face weights A, put \(D=A^{-1}/3,\ T=2I-DC^\top C/3\). The free changes are C times the columns
\[
 u=216D\,P8,\quad v=Tu+D(12P2+240J2),\quad Tv-u .
\]
The chart closes all neighbours of the support of u, so v is complete and the third column is exact on the measured faces. The first two columns are integral. Both give zero on IG, GH, HV. Indeed IG and GH have identical incidence, and the matrix from the two correction kicks to GH, HV is
\(\left(\begin{smallmatrix}-1/3&1/48\\-1/3&0\end{smallmatrix}\right)\).
The cancellation therefore uniquely fixes both corrections at the chosen P8 strength. Dropping either changes the internal release. For a late train the only column before the release is u.

Thus the intervening release has exactly the same internal electric inputs, even on coherent charge paths. The surrounding loops stay fixed during that release. Linearity then gives the table on **each** final vacancy. For vacancy I,G,H,V the off readings at H8 are respectively \(-11/18,-13/18,-5/6,0\). Only V clears 13.5 with the positive prompt tag. This yields .15876197 selected and .14840874 remaining. Even a resolved raw threshold can trace the changing vacancy distribution.

## A bounded test using every outcome

At H8 on write 3 or R10 on write 2 let \(p\) be the prompt fraction. For sign \(\sigma\), the reading has the law of \(B+\sigma aU\) with U an independent Bernoulli variable of mean p. The background B includes offsets and additive noise, identical across sign settings at this stop. It may differ between preparations. The nonzero gain in a must be fixed within each comparison. Average \(\exp(i\lambda X)\) on the **measured electric readings** X. These are two bounded scores, with no measurement of a carrier phase. Divide each signed mean by the off mean. The two ratios must be conjugates. Use the positive ratio, averaged with the conjugated negative ratio, for Z. Then
\[
 C_*=Z-1=p(e^{i\lambda a}-1),\qquad
 p=-|C_*|^2/(2\Re C_*).
\]
The identity needs a resolved nonzero off mean and \(C_*\ne0\). An alias or no observed contrast requires another frequency or a calibrated control. With \(\lambda=\pi/14\) at H and \(-\pi/4\) at R, each infers 1 in both source groups and .75 for either intervention. An attenuated but fixed non-aliased tag still gives 1.

At R10 on write 3, use the same calibrated electric scale as on write 2. The ratio must now equal
\[
 p\,e^{-7i\pi/18}+1-p-2d ,
\]
where d is the fraction delayed one write. The remaining fraction \(1-p-d\) misses both readings. The real part is .00651511 for the delay and .50651511 for loss. The complex coefficients can instead be checked with separate known prompt, late and off settings at this receiver. The distinction requires those calibrated responses to remain stable.

In these sharp predictions the off modulus exceeds .99, since the H phases span at most \(5\pi/84\). Absolute complex errors below .004 per mean cost at most \(\epsilon=.008/(.99-.004)\) per ratio. At the nominal leading phases \(C_*=-2p\) the resulting p error is at most \((2p\epsilon+\epsilon^2)/(4p-2\epsilon)<.0042\) for \(p\ge.75\). These are resolution requirements, with no archived precision assumed.

## 2b · How far the cancellation goes

Even on the separate [joint action proposal](../joint_field/ACTION.md), superpose the tag on three consecutive split writes with exchanges confined to this tree. In circulation coordinates write the electric operator as \(y+J_v\), with all vacancy-dependent shifts supported on the tree. Each magnetic kick acts on a spectator seam. Entering each electric factor the displaced y differs by zero on the tree. The change of the quadratic generator is therefore a scalar plus a linear function of y alone, commuting with the exchanges. It advances the relative flux by the free shear. The magnetic factor is quadratic in the conjugate field alone and advances the electric displacement by the other free shear. Induction gives the same translations of single-stop electric distributions through write 3 for any common initial matter and field preparation. This assumes the proposal's phase convention, no intermediate detection and no extra couplings. The sharp vacancy table need not hold there. A fourth electric factor can see the tag on the tree.

The test identifies a delay mixture against its specified alternatives. Random gains correlated with the timing choice, a changed receiver filter or an offset in the launch clock require further controls. The [deadline comparison](../row_26/deadline_floor.md) concerns one event on a different pulse. Here timing is inferred from distributions. No fixed conversion of this prompt fraction alone supplies the nonzero corrected area contrast \(\ln(3)/20\) on the parity split if the local survey hypothesis holds. A physical travel time, a proper boundary and its volume are still uncalibrated.

Reproduce from RER with `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_27.shifted_tag`.
