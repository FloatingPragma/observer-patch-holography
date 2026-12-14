# Can the neutral partner still answer after a charge impulse?

**Yes, over the twelve sweeps of the [charged recoil experiment](../row_02/charged_pair/impulse.md).** In the free flight a local phase on the lower changes the neutral partner's next position report at all 61 tested stops. In a separate flight over 93.66% of launches pass every check for separation at most seven links. A terminal comparison excludes losing all correlations at even one unknown count and then rebuilding them by the remaining visits. It also excludes an unread record of the lower's two-site cell at such a count.

[Calculation](partner_kick.py) · [Predicted records](partner_kick.json) · [Tests](test_partner_kick.py) · [Original persistence scope](SCOPE.md)

## The same eight launches

Use the [Level 4 path, held colours and fixed exterior](../row_02/charged_pair/README.md#what-changes-from-the-collision-experiment) from 4174 to 175. Release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`, archive SHA-256 `bcb6e3a640ca2d4214c754f6d02720a0b0754006203deb0b2831d1982c1e9593`. The archive supplies wiring and priorities. All probabilities here are calculated follow-ups.

The 200 holders count continuing records from release, including waits. Five aligned counts make a sweep. Charge locates the lower L at x. Neutral occupancy locates the upper U at y. Each ordered placement includes the electric writes for x. Use both supplied profiles at both exterior settings and the original ±.001 cell phase on L over the 24 prepared cells before inverse calendar conversion. The replay matches every earlier charge reading through count 60. The new position tests use the actual holder order without a conversion. Use fresh trials for incompatible measurements.

## Can a later collision fake survival?

First leave the pair free and at one chosen count t from 0 to 60 compare the sharp positions. Throughout, the chance of being within seven links exceeds .9686. At count **600** it falls below .098 on every launch. This rules out extending the early proximity claim indefinitely on this guide.

On another copy ask just whether the separation is at most seven at release and after each of 60 counts. Supply a coherent binary instrument preserving alternatives inside each answer. Reading the addresses and forgetting them would disturb the test. At 60, compare a passing copy with an independently prepared, unchecked copy of the same launch by exchanging the complete guides, including electric writes. Keep failures in the denominator. Define

    K = P(all pass) − 2 P(all pass and odd exchange).

This equals the squared overlap of the unnormalized passing branch with the clean terminal ray. The predicted **K exceeds .8935** on every launch. Leaving an unread record of just the lower's two-site cell after the check at 0 or at 30 reduces K below .038. The following bounds allow arbitrary later recollision under the registered visits.

| Alternative at one unknown count | Upper limit on K |
|---|---:|
| Entirely outside seven links | .246 |
| Mixture of products of L and U | .626 |
| Mixture of sums of at most two products | .879 |

**Why the bounds hold.** At each t form the joint histogram p of the two cell numbers ⌊x/2⌋, ⌊y/2⌋ in the unchecked flight. Put Bᵢⱼ = √pᵢⱼ. Its largest singular value squared is below .283 on all 488 comparisons. A normalized product of L and U has overlap with the clean ray ψₜ bounded by ‖B‖. Apply Cauchy within each cell pair, then contract B against the two vectors of cell norms. This even allows product competitors in the larger position space with coincident sites. The electric writes belong to L in this decomposition. By the Schmidt decomposition the squared overlap for rank r is at most r‖B‖². Recording L's cell leaves at most two possible rows in each recorded branch, hence rank at most two. A histogram error of .0001 in total absolute difference changes ‖B‖ by at most .01, giving the conservative squared overlap caps c = .295 and .590. A vector supported outside seven links has c = .032 by the free proximity rate.

For two unchecked copies the predicted odd rate at count 60 is zero. If one arm instead underwent any of these replacements at an unknown count followed by free visits, unitarity preserves the cap c against the clean reference. Its terminal odd rate would be at least (1−.590)/2 = **.205**. This statement requires a trusted clean copy. Comparing two identically disturbed copies could miss a common pure replacement.

Now calibrate Kₜ by delaying the first check until t and then doing every check through 60. Every Kₜ exceeds .8935. The replay computes these forward trials by adjoints and checks a delayed trial directly. Let Tₜ be the remaining all-pass map starting with that check, and z = Tₜ†ψ₆₀. Its norm is at most one and |⟨z,ψₜ⟩|² = Kₜ. For an alternative unit input u with |⟨ψₜ,u⟩|² ≤ c, resolve both vectors along ψₜ and perpendicular to it. Since c < .89 ≤ Kₜ,

    |⟨z,u⟩|² ≤ (√(.89 c) + √(.11 (1−c)))².

This proves the table. Earlier losses can only reduce the all-attempt contribution. A replacement immediately after a yes already lies in the passing subspace, so inserting that check again changes nothing. A .001 error in each of the two rates defining K or Kₜ still leaves both above .89. The proof permits classical mixtures over times, records and inputs. It requires a trusted independent reference and the stated later operations. It excludes a break on every attempt in the listed classes. It permits some failures, coherent alternatives across times and a widely spread correlated signal with some weight inside seven links. The monitored trials alone do not prove continuous proximity in free flight.

## A neutral-only test on free copies

Before the next matching apply iˣ or its conjugate to L alone. Ask whether U is at a left end of that matching one count later. The difference D between the two yes rates exceeds .0064 at every t from 0 through 60 and .151 at t = 1, 6, …, 56. Independent propagation of the two labels gives zero even for an entangled input, since the local pulse cannot affect U's marginal. In the native matching, distinct active links and waits also give zero difference. Their position blocks are disjoint and factor. A shared link permits the two orders to interfere.

For each active edge a,b = a+1 write ρ for the pre-pulse two-order block in order (L at a, L at b), including the writes. Set d = (6Fₐ+9)/216 for the baseline field F, g = π/4, w = hypot(g,d) and s = sin(w)/w. The output L at b has row (igs, cos w − ids) up to a common phase. Thus

    D = 4 Σ Im[igs (cos w + ids) ρ₁₂],     |D| ≤ W = Σ tr ρ.

W is the chance of sharing an active edge, measured separately. Copying just the parity of L's address preserves W and every sharp position probability but sets D to zero. The same detector bounds the joint exchange contribution to the next count. Put S = 2 Σ Re ρ₁₂. On all four baseline fields |1 − 2gs(cos w + ids)| < .054, so |S−D| ≤ .054 W. Even allowing .00001 error on each of the three rates, D > .82 W. The shared-edge part of the source generator, g(W−S), is therefore below .234 gW, compared with gW after the parity mark. This is a local exchange term on the input before the probe, with no claim of a conserved rest energy.

## Recoil with the checks in place

On separately stopped monitored copies use the original forward conversion and ask for L at or to the right of 4925. Use the **joint** probability of passing through that count and finding L there. Form the same signed current response, 24 times the positive-minus-negative change in this probability across a sweep divided by .002.

| Field | Profile | Sweep 1 | Sweep 12 |
|---:|---|---:|---:|
| −1 | First | .20645 | −.60733 |
| −1 | Second | .20469 | .44657 |
| 0 | First | .18853 | −1.56310 |
| 0 | Second | .22188 | 1.34799 |

Both late signs survive, allowing 10⁻⁶ per joint probability (.048 on the response). This statistic includes loss from the checks. It does not isolate a velocity, a mass or a particle species. The calculations use binary64, with instrument tolerances above given as sensitivity tests. The stops, aperture and thresholds are exploratory.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_04
.venv/bin/python -B -m "$p.partner_kick"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_partner_kick"
~~~
