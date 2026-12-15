# One missed inspection separates two entropy readings

**I and V together can recover the full GHI class entropy slope in six writes.** Inspecting the vacancy after every sweep instead loses one steady change for the entire history, even with launches at both ends. This gives a test for a proposed area survey, with no length or area inferred from vacancy counts alone.

[Rates](two_doors.json) · [Replay](two_doors.py) · [Interval and integer checks](test_two_doors.py) · [Physical target](physical_balance.md)

## 2a · One source and two local answers

Use the [four-holder follow-up](return_clock.md) on fresh copies of the GHI input from the [nine-holder steady release](nested_screen.md). Level 202, radius 3000, seed 2026120202, release `20261203-electric-seams-v1`, manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. The receipt identifies all homes. These are simulated follow-ups with supplied transfer, a fixed exterior and separate clocks from the source.

Uniformly permute the three occupied slots, discarding the permutation. This supplied preparation preserves the symmetric, mixed and alternating weights \(p_s,p_m,p_a\), and hence the class slope at the uniform blank. Start the vacancy at V on I–G–H–V with links zero, or route it to I by booked full exchanges HV, GH, GI before release, writing −1 on each link oriented toward V. This preserves occupied order and the exterior. Repeat IG, GH, HV in priority order 9, 11, 35. I and V count continuing writes including waits. At shared end-of-sweep appointments ask separately whether each is vacant. A joint miss preserves coherence inside. Include all trials.

**Start at I and first ask at six.** The answers are return R at I, transmission T at V or neither. Columns give probabilities for normalized sectors. Each row uses the same instrument.

| Write | Answer | Symmetric | Mixed | Alternating |
|---:|---|---:|---:|---:|
|3|R|.50000373|.50000373|.50000373|
|3|T|.12499720|.12499720|.12499720|
|6|R|.11784759|.12510729|.13236699|
|6|T|.62425350|.57739693|.62425350|

The first sweep cannot distinguish any sector. At six T gives \(p_m\), then R separates the other two. The replay uses the actual v4 gate on six orders of three distinct colours. Each path acts by linear combinations of occupied permutations. After averaging the order, their expectations are normalized characters. On identity, transposition and three-cycle these are \((1,1,1),(1,0,-1/2),(1,-1,1)\), covering repeated colours too. Separate interval arithmetic propagates each irreducible block.

For the [class register](free_switch.md), put \(a=\ln2/3+\ln3/10,\ k=3\ln3/10\). The sum of odd probabilities is \(3(1-p_s+p_a)/2\) and the switch rate is \(w=3p_m/4\). At the blank \((10,16,1)/27\), the full first variation therefore obeys
\[
 -dS=dZ=\tfrac32 a\,d(p_s-p_a)+\tfrac34 k\,dp_m
   \simeq -70.43894158\,dR-5.27541344\,dT .
\]
The gains come from the two sector contrasts, without using measured entropy changes. Errors at most ε on each rate difference cost less than 76ε nats. Up to a common offset this is a positive score on T and neither, with zero on R. The gain ratio uses the specified entropy register. If an independently normalized physical budget is a mean of this three-outcome table alone, matching two independent drives requires these two score differences. The [matched switch](blank_capacity.md) and the following steady test are independent.

## A control blind at every sweep

Let F be the unprobed nine-holder sweep before DG to before DG, and \(Y_j=(F^j-F^{-j})/(84i)\). Add t times
\[
 Y=(338597Y_1+1113936Y_2+609792Y_3)/2062325
\]
to the [faithful blank](local_ceiling.md). Both signs at \(|t|=1/16\) are admitted since the norm is at most 1/42. Integer traces give zero changes of both three-cycles on GHI and the same slope \(c=1222993/32997200\) for each swap. These permutations span the invariant triple algebra. Thus even **without** randomizing the order the mixed block is fixed and \(p'=(c/2,0,-c/2)\). The required slope is .01895301 nats. The six-write return slope is −.00026907. Errors below .000016 per arm resolve the sign.

In a sweep from vacancy index i to j, exactly
\[
 j-i+\mathbf1_{i>0}+\mathbf1_{j<3}
\]
contacts touch it. Indeed it either moves left once and stops, or passes the left opportunity and then moves right until its first stay or the end. Those contact amplitudes coincide in the symmetric and alternating sectors. Each other appointment contributes the relative factor −i. Over many sweeps the displacements telescope and each intermediate position contributes two to the count in the interior or one at an end. **If both ends answer every sweep**, every path with the same transcript and final position has the same relative phase. Summing unresolved paths and then probabilities gives identical transcript laws for the two sectors. This includes stopping rules and measured answers later ignored. Additional diagonal vacancy checks do not break the argument. Omitting the first inspections does.

Even sampling every n sweeps cannot recover this change from **transmitted first-hit times alone**. On the vacancy coordinates let J reflect the path and then multiply by \((-1)^i\). The electric price is \((3-i)/108\). The alternating signs negate the off-diagonal vacancy swap. With \(g=\pi/4\), this gives
\[
 J H_e^s J^\dagger=(3/108+2g)I-H_{2-e}^a,
 \qquad JU_sJ^\dagger=e^{-3i(3/108+2g)}U_a^\dagger .
\]
Here U is one sweep. Reflection reverses contact order. With Q the interior projector, the transmission block of \(U^n(QU^n)^{j-1}\) maps to the adjoint of the same directional block up to phase. Each transmitted first-hit probability therefore agrees. The return block maps to the other end instead.

## 2b · A fixed total and opposite transport slopes

Stop at the first end hit, including a stay. Add expectations for one launch from each end. For an order-averaged triple ρ, the direct sum D of four copies commutes with each gate. With \(M=QU^n\), the sum of the two launch densities is \(D-MDM^\dagger\). The surviving densities telescope to D. For n equal to 1, 2 and 5 the test bounds \(\|M^{1024}\|^2<10^{-17}\) in every sector. Thus each vacancy position supplies one expected visit per inspection stage summed over both launches. Total expected inspections are four. Each end receives one total hit, so eventual transmission agrees in both directions.

For the fixed-pair switch drive, per unit w this common transmission changes by **−.05213265** for every sweep and **+.02709605** for every fifth sweep. The pooled occupancy stays fixed in each protocol. Changing the inspection changes the dynamics. These exclude a common monotone conversion from throughput with this occupancy proxy to the required positive change k. More strongly, with every sweep inspected, any area and volume reconstructed solely from the full transcript laws stay fixed on Y while S changes. A real independent volume could vary, or the survey could resolve other records. Testing \(\eta\,dA=dZ\) requires independently matched proper volume, the same physical region and separate area calibration. No proper time, lapse or gravitational strength follows from these clocks.

## Can one area at fixed volume explain both answers?

For an I launch the columns below are variations per matched switch w and per sine dial t. With the first check at six,
\[
 \partial_{w,t}(R,T)\simeq
 \begin{pmatrix}0&-.00026907009\\-.06247542303&0\end{pmatrix},
 \qquad \det\simeq-1.68103\,10^{-5}.
\]
If both probabilities depended smoothly on the preparation only through one area and a volume stationary on both variations, their derivative would have rank at most one. Even errors below .000134 per slope preserve rank two, since the smallest singular value exceeds .000269. This excludes the proposed one-parameter response on that domain. It leaves open measuring area in the presence of another varying quantity such as scattering. The smaller response relies on the electric phase. As changed-law controls, setting the electric coefficient χ to zero removes the sine signal, and reversing it reverses that signal. The checkerboard sign alone conjugates the symmetric generator at χ to \(2gI-H^a_e(-\chi)\). Real generators then give complex-conjugate amplitudes up to a phase. The native value is χ = 1/108.

**A reverse-launch check without intermediate questions.** The reflection identity above gives opposite sine slopes for the I and V return rates at every common stop. Their equally pooled rate loses this signal. And the through rates obey
\[
 T_{V\to I}(n+2)=T_{I\to V}(n)
\]
for every n in sweeps on each order-averaged sector. Thus a two-sweep shift is present even at fixed χ and unchanged clocks.

To see the origin of the shift, let \(X_e\) indicate vacancy index at most e. The electric cost is \(\chi\sum_e X_e\), and each indicator commutes with every other edge's exchange. Split the two idle phases at each edge evenly around its own gate. This gives symmetric matrices
\[
 A_e=e^{-i\chi X_e}e^{-i[g(I-S_e)+\chi X_e]}e^{-i\chi X_e},
\]
with \(S_e\) the full exchange. Write \(A,B,C=A_0,A_1,A_2\). The physical sweep is \(ZLZ^\dagger\), \(L=CBA,\ Z=e^{-i\chi(X_0-X_2)}\), so the difference is an endpoint phase. Since \(AC=CA\),
\[
 L^{n+2}=CBC\,(L^{\mathsf T})^n ABA .
\]
Indeed \(L^2=CBC\,ABA\) and \(L\,CBC=CBC\,L^{\mathsf T}\). For V to I the outer factors act unitarily within the input and output sectors, leaving their normalized squared block norms unchanged. Transposition gives the other direction. This identity compares occupancy at a specified stop, not first detections or an independently calibrated light speed.

Replay from the repository root

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$m.two_doors"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_two_doors"
~~~
