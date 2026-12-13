# Can two independent teams account for the signs when they meet?

**The two colours arriving at a meeting fail a product test at every one of 21 successive sweep starts.** A recorded split of the same launch gives the opposite sign on the next sweep. Even that split must eventually regenerate a shared colour signal under repeated testing. The signal tests interaction and coherence. Its later return alone cannot establish uninterrupted binding.

[Predictions](crossing_reference.json) · [Calculation](crossing_reference.py) · [Integer checks](test_crossing_reference.py) · [What transfers from the neutral pair](../row_04/pair_reference.md)

## A phase comparison with the actual charges and signs

Use the [six signed inputs](escape.md#one-launch-and-one-release) on holders 1557806156 through 1557806862. Both vacancies, six positive reports, two uppers and two lowers remain mobile, including the companion. Keep the actual eleven flux writes, fixed zero exterior, parked faces and four matched continuing counts per sweep, including waits. The priorities come from Level 202, radius 7,904, release 20261203-electric-seams-v1, manifest SHA-256 c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac. The trials are simulated follow-ups.

On fresh copies choose one of the seven bonds 2 through 8 uniformly. At its scheduled visit ask whether the third and fourth positive reports in path order occupy this bond. Only charge positions are needed. If yes, test the odd sign of exchanging their colours, without copying their names. All other outcomes count as misses. Let m and p be seven times the respective frequencies of meeting and meeting with odd sign. The reading can be just before or just after the visit, because this equal-charge rotation commutes with the sign. The corresponding contribution to the **sum of visit generators** is 2g p radians per sweep, with the [same g=π/4](../local_energy/BRANCH.md).

For an independent check compare the entire sweep U coherently with a reference V. In V suppress only the equal-charge turn when ranks three and four meet. Keep the electric square and every other contact, including all movements between charges. This is a supplied controlled comparison. In particular it permits correlated positions and electric motion. The [neutral one-marker polynomial](../calibration/RESPONSE.md) does not apply to these charged teams.

Write Cⱼ for the projector on the meeting just before its visit, pulled back to sweep start by the preceding reference visits. Write Pⱼ for the analogous joint odd projector. No two meetings can occur in the sweep. After meeting at j the prefix through j has exactly three positives, and no later gate can change that number. An earlier or later meeting at another bond would require four on one side of that cut. Equivalently the transition block from one meeting to the next is zero, so the Cⱼ are mutually orthogonal. The [ordered transfer check](test_rank_gap.py) includes every placement. The statement uses no intermediate measurements.

On a meeting the extra rotation is identity on even and −i on odd. Its electric term cancels in the comparison. In the relative product all cross terms between different meetings vanish. Thus with C=Σ Cⱼ and P=Σ Pⱼ,

    V†U = I − (1+i)P,     m=⟨C⟩,     p=⟨P⟩.

Both sums are projectors. In particular the minus port probability comparing the two sweeps is p/2. The replay tests this identity on the full input matrix by separately evolving both arms. Neither p nor m is assumed conserved on repeated unmeasured flights.

## A discriminating control on the same input

If the two incoming colours on each meeting have a mixture of product preparations, then 2p≤m. Indeed the exchange mean on a product of colour densities ρ and σ is tr(ρσ)≥0. Mixture weights may depend on location, charges and history. The hypothesis concerns the colours **at arrival**. A prior interaction can create entanglement.

| Start of test sweep | Meeting m | Odd p given a meeting | 2p−m |
|---|---:|---:|---:|
| Release | >.5999 | >.894 | positive |
| Every 4 counts from 0 through 80 | >.358 | >.583 | >.103 |
| Every 4 counts from 48 through 80 | >.358 | >.583 | >.178 |
| After a higher-cost split recorded at 20 | >.10 given the flag | 1/3 | −m/3 |

The last row uses [the single flag for a balanced vacancy gap and both determinants above the floor](rank_gap.md#two-local-determinants-then-one-more-chance-to-meet). Among original attempts, meeting on the next sweep exceeds .00198 and the shared octet at 24 exceeds .00088. Suppressing the crossing turn on that sweep gives zero octet. A different split or other initial colour signs can give another answer.

The table uses strict integer minors on the rounded [36 input probes](escape.md#how-36-binary-frequencies-suffice), hence covers mixtures and coherent combinations of all six columns. The stored meeting and odd banks are the summed rates in billionths, before any division by the flag rate. If both summed rates have error at most ε per probe, the lower bounds on 2p−m lose less than 48ε. At .0001 error on each of the two raw random-bond frequencies, even multiplying by seven leaves the sign positive throughout the uninterrupted window. The rare flag and conditional numbers are nominal bounds. No sampling or exact propagation precision is assumed.

## What every later window must contain

Within the [five-dimensional colour space](octet.md#where-the-three-bits-come-from) write D for the product of the two colour determinants and O=I−|D⟩⟨D| for the shared octet. The reference visits preserve O. They only permute colours within either team or move the ordered ranks. Each Cⱼ therefore commutes with O. On the corresponding incoming subspace the meeting turn T=(I+iS)/(1+i) has

    ⟨D|S|D⟩=1/3,     |⟨D|T|D⟩|=√5/3.

The sum of the two rank-one determinant projectors before and after T has largest eigenvalue 1+√5/3. Hence

    O + U†OU ≥ (1−√5/3) C.

This also holds with the left side restricted to meeting branches by C. One can test that version by requiring a meeting and an octet on the chosen link and the six ordered positives, randomly just before or after the turn. On any initial D input the outgoing octet probability is exactly 4m/9 and p=m/3. This applies even with a coherent superposition of different placements and link records.

### How often must the ranks meet?

For any T consecutive complete sweeps let h_c sum the seven individual meeting probabilities over those sweeps, with index c=0,…,6 for bond j=2+c. The following argument also covers unnormalized survivors when checking O at each sweep boundary and retaining only the determinant outcome. Write L for the sum of the masses entering the sweeps. For free evolution L=T. Then

    L ≤ 67183 + Σ_c w_c h_c,
    w = (27994,4669,799,259,799,4669,27994).

To prove it, count rank four just before each of those seven visits. Let s_c sum its probabilities of being at position 3+c before bond 2+c. At any other fixed stage of each sweep the sum for that site differs by at most one. The [marker balance argument](rank_gap.md#one-ordered-marker) applies because only two incident bonds can change its site, each once. With one intervening visit sum the change of a prefix probability, with both sum the change of the site probability. In either case the sum telescopes. The initial mass is at most one, and the final surviving mass plus all discarded mass is at most one. The O question commutes with the positions. Thus L≤7+Σ s_c.

At c=0 the preceding site must contain rank three, so s₀=h₀. At c>0 the amount v=s_c−h_c has a nonpositive-charge report just before rank four. Let u and u′ count the opposite order on that same bond before and after its visit. Each is at most s_{c−1}+1. For any such unlike charges the squared electric change is at most 36. The [registered sine formula](../../SPEC.md#the-local-comparison) with detuning at most 1/6 gives hop probability above .49, verified by the rational sine bound in the calculation. Taking norms across all other alternatives and all sweeps permits destructive interference,

    √(.49 v) ≤ √u′ + √(.51 u),
    .49 v ≤ 1.7 u′ + (17/7) .51 u,
    s_c ≤ h_c + 6(s_{c−1}+1).

Iterate. With b_i=1+6+…+6ⁱ the coefficients of h_c are b_{6−c} and the constant is 7+6Σ_{i=0}^5 b_i. Reflect the argument using rank three on the other side of the very same visits and average the bounds.

### What the observers can infer

* **Free.** In any window of T sweeps the sum of the meeting means is at least (T−67183)/27994. The boundary inequality gives a long-run lower frequency of (1−√5/3)/(2×27994), **over 4.54 per million** for the octet on unmeasured flights stopped on fresh copies. Requiring the scheduled meeting as well, with a random one of seven bonds and a fair choice before or after, gives over .64 per million in the long-run average. This is no pointwise lower bound at every count.
* **Monitored.** Ask O at release and after every sweep until the first yes. Each surviving copy starts the next sweep with the determinant direction. The first yes removes mass 4m/9 per sweep, so Σ h_c≤9/4. Taking the increasing limit of L bounds the mean first detection delay by **130,169.5 sweeps**. This protocol changes the subsequent motion. The reference suppressing that one rotation can retain the determinant answer forever.

Thus a shared colour reading must recur in the indicated average sense even when starting after an observed split. The experiment resolves a contribution to duration and a joint interaction on the actual signed path. It cannot turn a recreated colour correlation into a persistent identity, a conserved binding price or a threshold for escape.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_13
.venv/bin/python -B -W error -m "$p.crossing_reference"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_crossing_reference"
~~~
