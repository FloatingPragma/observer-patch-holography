# Seven local probabilities recover both pairs

**2a · One question.** At A (1597171498) or independently at E (1597171516), ask whether colour 1 is present. Use returns **7, 9, 10, 11, 12, 13, 14**, one terminal read per fresh copy. The answers determine all 30 placement probabilities at any return for an arbitrary common preparation on the four internal orders of BC/AD. No scalar pulse, angular control or intermediate mark enters the inverse. The seven delays were selected for conditioning on the calibrated transfer among settings disjoint from the reserved returns.

[Calculation](local_strands.py) · [Certificate and scores](local_strands.json) · [Independent tests](test_local_strands.py) · [Lean symmetry identities](LocalStrands.lean)

## Domain and proof

The [opening](opening.json) comes from `20261203-electric-seams-v1`, Level 202 radius 3,000, seed 2026120202, manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. The supplied continuation is the 120-word [two-pair release](strand_motion.py) with zero exterior and the electric price. The two weak labels 4 and 5 start at BC, colours 2 and 3 at AD and colour 1 at E. Allow any distribution and phase coherence on all four orders. A return is one cycle of BC, then AB and CD, then DE, with the same calibrated visits and release record on each copy. The probabilities use cycle counts. The [local clock test](strand_clock.md) concerns the sharp preparation and does not supply a modular calibration for every unknown input.

Exchanging colours 2 and 3 leaves the electric readings unchanged and commutes with each swap. Both the detector and all joint placement tests are invariant. Let \(U\) be one cycle and \(L\) the insertion of the four orders. For a test \(P\), use its effect \(L^*(U^n)^* P U^n L\). In the order 24531, 25431, 34521, 35421 every invariant effect has blocks \(\left(\begin{smallmatrix}B&C\\ C&B\end{smallmatrix}\right)\) with \(B,C\) Hermitian of size two. The real coordinates of each block are the diagonals and the real and imaginary parts of the upper off-diagonal.

At each end stack identity and the seven local tests as rows \(H\). At 192-bit interval precision the determinants have absolute values above \(4.24\,10^{-11}\) and \(3.00\,10^{-11}\). A target row \(f\) has score \(fH^{-1}\) applied to one and the seven rates. This is an operator identity on the four orders. It includes preparations entangled with an untouched reference when only the released system is read.

At return six the certificate lists eight independent unsigned bins among fifteen. Their determinant magnitude exceeds \(6.66\,10^{-13}\). Thus the full unsigned table itself requires at least seven scalar probabilities plus normalization. With fewer, a nonzero traceless Hermitian perturbation in this eight-dimensional space annihilates every measured effect. Small perturbations of \(I/4\) with opposite signs are both physical and differ on a bin. This minimum concerns arbitrary mixtures, fixed linear probabilities and the whole table. Every selected rate also has nonzero coefficient for the five-hit sum within the stated seven-setting bank.

## Which measurements check the prediction?

The [calculated terminal table](strand_clock.json) gives each local mean by summing the six entries in which neither pair uses that home. The inverse receives only those marginals at the seven indicated returns. The maximum discrepancy to a separate interval calculation of these means is below \(1.52\,10^{-11}\). The numerical allowance is \(5\,10^{-11}\) per rate. The seven local probabilities were not independently sampled. Removing the launch coherence on BC changes a local probability by more than .0368 at A and .0661 at E.

All 150 reserved placement probabilities at returns 1, 2, 3, 5 and 6 agree within \(1.90\,10^{-11}\). The [ten simulated hit counts](strand_motion.json) use a separate pulse detector on \(2^{24}\) trials per setting. Each agrees within the supplied .000491 allowance. The sampled counts are a check of the five scores. They are absent from the inverse.

**2b · Three directions.** Excluding normalization, the maximum absolute coefficient sum is below 10.197 per reserved placement and 14.076 for the five-hit sum. Multiply these by the per-rate absolute error for the respective allowances. The sum is 2.52971803 at either home. With the ten calibrated positions and the [five-group implication](StrandMotion.lean), any matching of the fresh terminal marginals must put more than .17657267 of its mass on relative positions spanning three affine dimensions with the opening. Rounding each local rate to the nearest sixteenth and allowing an extra 1/32 per rate still gives lower bounds .08174 and .04849 respectively. This implication uses the material ruler. No definite intervening path or joint distribution is inferred from the unmarked samples.

## A single yes frequency for the plane test

Write the total as \(S=b+\sum a_i p_i\). The receipt rounds all eight coefficients to integer multiples of \(10^{-10}\), with total absolute error below \(10^{-9}\). Draw a delay using the absolute integer tickets, independently of the launch. At that return ask whether colour 1 is present, complementing the answer for negative tickets. For total absolute weight \(L=\sum |a_i|\), the resulting yes probability \(q\) gives \(S=b+\sum_{a_i<0}a_i+Lq\) within the coefficient allowance. There is only one terminal bit per fresh release and one final frequency. The protocol still uses seven possible delays. With rounding allowed, \(S>2\) if A sees a rate above .650019 or E above .341362. The calculated rates exceed .687652 and .387955 respectively. This is a proposed randomized measurement. It uses no extra count data. Apply sampling error to the frequency before comparing a measured lower bound to either threshold.

## Which extra question determines every effect?

A global interchange of 2 and 3 is invisible at every delay of the colour-1 reader. Ask instead for colour 2 at returns 1 through 15, or add that question at 7 through 14 to the seven colour-1 settings. In both cases identity and fifteen probabilities span all sixteen Hermitian launch coordinates at each home. A finite adaptive event with known outcome maps and fixed active memory gives one effect by pulling the selected leaves backwards through the maps. Thus either extended reader suffices even for that comparison. These are rank certificates, without added trial counts.

For a uniform error bound subtract \(I/2\) from an effect. Every coordinate then has magnitude at most \(1/2\). On the invariant comparison the maximum coefficient sum over all box corners is below 533. On the extended readers the triangle inequality on inverse rows gives a bound below 6,636. These conservative factors multiply a uniform input error. Changed visit dynamics or uncalibrated apparatus require new comparisons.

## Replay from RER

~~~sh
k=model/candidate_laws/reciprocal_seam_v4/research/carrier_motion
.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.research.carrier_motion.local_strands
.venv/bin/python -B -m pytest -q --runxfail -W error -o consider_namespace_packages=true "$k/test_local_strands.py"
(cd Lean && lake env lean -DwarningAsError=true "../$k/LocalStrands.lean")
~~~
