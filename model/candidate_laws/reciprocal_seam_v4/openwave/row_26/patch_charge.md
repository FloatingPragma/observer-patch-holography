# Can neighbouring modular charges give one conserved reading?

**Yes for a unique reference in the following stationary family.** Holder 16 combines three local repeat frequencies. They predict the first entropy response of all three holders for every supported variation. The test uses the weights of the independently derived [conserved duration response](../consensus/duration_source.md). Adding the two readings at launch fails. Even an exact match of every adjacent pair table at all ages can hide a failure. A separate comparison between the ends resolves it.

[Calculation](patch_charge.py) · [Predictions](patch_charge.json) · [Checks](test_patch_charge.py) · [Pair action](../consensus/area_action.md) · [Full comparison](../consensus/volume_test.md)

## What is measured

Use the registered Level 1 contacts on 0–16–12 from release `20261203-electric-seams-v1`, seed 2026120113. The receipt gives the wiring and manifest hashes. These are simulated follow-ups with one colour at each site, a lower held at 3, fixed fluxes −1 and −2, alternating visits A on 16–12 then B on 0–16. Each holder counts continuing records from release including waits. The calibrated relative action on one visit is 2g times the odd projector, g = π/4. The electric term 5/108 radians is common.

Prepare a positive mixture uniform within each of the three admitted sweep branches S,L,H of ranks 10,8,8. Exclude the alternating ray as in the pair experiment. Discard the preparation draw. This restriction and access to coherent variations are supplied. The comparison concerns normalized admitted preparations, with all subsequent answers retained.

Let pⱼ be the odd frequency of the next active pair after j undisturbed visits. On a fresh copy 16 tests the [same colour before and after that visit](../consensus/duration_source.md#two-ways-to-weigh-the-same-release), averaged over four bases. The repeat rate gives pⱼ = 3−4rⱼ. Use other copies for the nine individual channels, six even and three odd, or their calibrated product reconstruction. At the stationary reference the common odd probability is p. The channel probabilities are (1−p)/6 and p/3 respectively. Their entropy differential is

    δHⱼ = s δpⱼ,      s = ln[(1−p)/(2p)].

The shared holder is uniform and its first entropy variation vanishes. These are derivatives of the specified registers at the reference, without an assumption about additivity on overlaps.

## A precise consistency test

Ask for the whole register's entropy derivative to equal **twice** the weighted local derivative, counting two visits per sweep,

    δH_all = 2(2 δH₀ + 3 δH₁ + 2 δH₂)/7 = 2s δ⟨Q⟩.

Use a complete basis resolving the three branches and their multiplicities for the whole register. A regional use would need this joint measurement or an equivalent reconstruction. The [three-repeat identity](../consensus/duration_source.md#why-three-readings-suffice) gives ⟨Q⟩ = (2p₀+3p₁+2p₂)/7 at every starting count. The conserved relative duration response per sweep is 4g⟨Q⟩. Thus the conversion is s/(2g) nats per radian. This is a specific test of the timing and normalization, stronger than agreement on one selected perturbation.

Write r = 1/√7, a = (1−r)/2 and b = (1+r)/2. The [branch responses](../consensus/volume_test.md#two-frequencies-and-an-independent-prediction) of Q are 0,a,b and 1 on the optional alternating ray. Both adjacent pairs have the same p at every stop on these mixtures. If a branch of rank n has weight w, its modular charge per outcome is −ln(w/n). Two-sided transfers between any two branches therefore force weights proportional to

    10, 8 exp(−2sa), 8 exp(−2sb), d exp(−2s),

where d = 0 omits the alternating ray and d = 1 includes it. Conversely these weights give the entire modular operator 2sQ plus a scalar on the support. This proves the derivative identity even for coherences, all 26²−1 trace-free directions at d = 0. It asserts no finite entropy identity away from the reference.

Consistency requires the mean of Q in that mixture to be p = 1/(1+2 exp s). Clearing denominators and writing Y = exp(rs) gives

    F(s) = 16(aY+b/Y) − 10 − 8 exp(−s)(bY+a/Y) + 2d exp(−s) = 0.

This has at most one root. The derivative is 16r(aY−b/Y) + exp(−s)[16ab(Y+1/Y)−2d]. The first term has derivative at least 32r²√(ab) > 2. For s ≥ 0 this gives F′ ≥ −16/7 + 2s + (34/7) exp(−s), whose minimum is positive. For s < 0 use exp(−s) ≥ 1/Y to obtain F′ ≥ (34/7−16rb)/Y > 0. Full support gives only s = 0. With the exclusion the [rational Taylor test](test_patch_charge.py) brackets s between .5500725326 and .5500725327, giving p ≈ .22387605 and the conversion .35018705. The law does not select this mixture.

## Two tests that can fail

* **Withhold the outer comparison.** From the repeat rate .69403099 infer p, then s and the predicted symmetric weight S from the normalized list. The outer odd probability is 3(1−S)/2−2p by the sum of the three odd projectors. Observers 0 and 12 compare their colours in a common basis. Their predicted match probability is half of one minus this outer odd probability. It is .35986227. Adding .1(r,−b,a) to the three weights preserves both complete adjacent pair tables at every age. The observed end frequency becomes .38820961. Within this three-branch family p and the end match determine all weights. An absolute error of .0001 per repeat or match costs less than .0042 in the predicted-minus-measured difference, since |ds/dp| < 6 on [.22,.23] and |dS/ds| ≤ 2. The original uniform 26-channel reference also fails, with zero whole entropy derivative and positive s.
* **Change a coherence.** Add t times the difference of projectors onto (121−211)/√2 and (121+211)/√2, at t = ±1/128. The odd slopes measured on visits 0,1,2 are 0,1/2,3/4. Their predicted whole slope 6s/7 ≈ .471491 agrees with the branch measurement. The two simultaneous launch slopes add to s ≈ .550073. The finite difference is exact for the probabilities. Given s, absolute repeat errors of .00001 cost at most 2s·512·.00001 < .006 in the timed prediction.

## Physical scope

This supplies one finite material comparison for [G2 and G3](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L254-L292). The [Lean entropy conventions](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/Entropy.lean) keep bulk and edge readings distinct. There is no area inference here. The slope even falls below the π²/8 minimum per end of the [symmetric segment test](../consensus/volume_test.md#changing-the-reference-cannot-rescue-a-symmetric-link-assignment). Proper clocks, regional kernels, conserved physical stress including apparatus, common area calibration and a gravitational response remain open. The common stock price cancels in every direction. No absolute rest energy or extra gravitational source follows.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
python -B -m "$p.patch_charge"
python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$p.test_patch_charge"
~~~
