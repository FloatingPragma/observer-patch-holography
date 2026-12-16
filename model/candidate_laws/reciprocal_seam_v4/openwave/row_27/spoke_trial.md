# A third spoke at holder 4

**Three directions are resolved in a colour comparison.** Its squared range between 3 and 5 is about 2.8944. The [stopped field survey](guide_scale.md) gives 3 at the same unit contact length. These are competing calibrations. The third spoke cannot simply extend the planar survey while keeping those ranges.

[Trial](spoke_trial.py) · [Simulated counts](spoke_trial.json) · [Checks](test_spoke_trial.py) · [Registered appointments](../row_26/probe_guide.py)

## 2a · First colour reply

Use entry 1235 of Level 202 r13952, seed 2026120202, release 20261203-electric-seams-v1, manifest SHA-256 `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`. The [extract](guide_scale.json) and [priorities](../row_26/probe_priority.json) register the contacts. The launches and outcomes below are simulated follow-ups on a separate four-holder tree.

Hub 4 (1370899719) visits 5 (1370899718), 3 (1370899716) and X (1370899717) in priority order 17, 30, 35, repeated. Their ports towards 4 are 3, 1, 10 respectively. Supply one upper colour at every site, flux +1 from 4 to X and zero on the other two links. The fixed exterior sums at 4, 5, 3, X are 0, 1, 1, 2 in thirds. On each fresh trial start immediately before the sender's contact with 4, or before the destination's contact if 4 sends. Record at the first possible reception. For example 35 uses visits 3X5, while 53 uses 53. The [free gate](../../SPEC.md#the-local-comparison) has a common electric phase here.

Use the transmitted sign protocol of *Six distances and three readings per stop* in the spacetime appendix. Independently randomize the three bystanders uniformly. Share a uniform filter p among twelve. Prepare its positive colour ray. At a tip i let \(J_i\) be the difference of positive and opposite projectors for its port towards 4, with \(J_4=0\). Apply \(T_i=\exp(i\theta J_i)\) at launch and undo \(T_j\) at reception. A quarter turn uses three opposite signed pairs of [booked pulses](../../charts.py) at π/6, a half turn six. Measure the sign at p, replacing zero by a fair sign. Record the mean r at zero angle. For mean y choose the quarter turn with probability 4/5 and otherwise the half turn with the sign reversed. Keep every attempt.

For k hub visits the idle mean is \(r=2^{-k}\). Each encounter with a fresh uniform partner halves the incoming polarization. The receiver's normalized mean before sign reversal is \(v(\theta)=\operatorname{tr}(T_j^\top T_i)/3\) by the isotropic filter average. The real rotations give only constant, first and second cosine terms. Thus

\[
 s_{ij}=9/4-15y/(4r)=-3v''(0)/2=\|J_i-J_j\|_F^2/2 .
\]

The simulation evolves all four colour registers without intermediate reads. Reversing X's turn predicts \(s_{X3}=2-2/\sqrt5\) instead of \(2+2/\sqrt5\). The mixed mean increases by more than .059. A half turn alone misses the reversal.

## 2b · Which geometry follows?

Use only idle and mixed counts, separately in each direction, with 4 as origin. The three arms have squares within .0002 of 1. All six directed tip squares lie in [2.8937,2.8950]. For \(2^{32}\) simulated independent attempts per question the simultaneous error .0002 for 28 sign means has failure probability below \(4\cdot10^{-36}\) by Hoeffding, including rounding of simulated probabilities to twelve decimals. This covers sampling only. The observed references exceed .1247. Since \(|y|\le r\), each square has error below .0121. The Gram matrix \((s_{4i}+s_{4j}-s_{ij})/2\) therefore has row-sum error below .0484. Both orientations retain a smallest eigenvalue above .055. No coordinates enter the reconstruction.

The calibrated turns supply the length convention. Their common-axis Gram has diagonal 1 and off-diagonal \(-1/\sqrt5\), versus \(-1/2\) in the field survey. With additive transport, directions 23, 34, 45 already use all three distinct axes. Retaining their planar distances fixes the Gram on all three by polarization, including the X axis. Within the colour convention the signed counts instead place holders in two layers only, separated by \(\sqrt{(1-2/\sqrt5)/3}\) contact units because consecutive steps alternate sign. This experiment supplies neither a polar tangential length nor a change under the live neutral preparation. Testing the area alternatives still needs an independently calibrated transverse length and bearing on that preparation, or a theorem connecting these comparisons.

For a finite balanced supply, the test lists disjoint enrolled exterior chains. On the two three-link chains from 3 and 5 put outward readings 1, 2, 3 ending at parked charges 1, 1, −3. Use 2, 3 from X ending at 1, −3. Leave other links quiet. This resets the exterior on fresh copies and keeps those contacts out of the release.
