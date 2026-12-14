# A stronger separation one period later

**Leave the receiver unread at the first possible arrival.** At count 16 observer 1557806201 can find an upper with three vacant holders behind it on more than 2,837 per million N releases and 5,593 per million P releases. Every coherent input on the two mobile lines passes these floors. Reading the receiver at count 12, even if both answers are kept, reduces the later signal.

[Terminal rates](delayed_gap.json) · [Calculation](delayed_gap.py) · [Checks](test_delayed_gap.py) · [First arrival and follower bound](front_gap.md)

## 2a · One later visit, two experiments

Use the [same input pair](free_pair_gap.md) on the last ten holders from 1557806147 to 1557806862 and the [same extended path](front_gap.json) on Level 202, radius 7,904. Release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. These are simulated follow-ups. Supply d empty places outward of 1557806147, park the companion one farther out, keep faces parked and exterior zero. All internal visits and electric writes remain live. Matched counts include waits.

* **Free.** At the second appointment when the outer receiver could receive an upper, ask for an upper there and three consecutive vacancies back toward the original ten. There is no earlier observation.
* **Control.** On fresh copies also ask that receiver at the first eligible appointment whether it has an upper. Preserve all alternatives within either answer. Apply the same terminal test with no change to the appointments. Count all launches. Report both the joint rate of early no and terminal success, and the total terminal rate over both answers.

The table gives lower bounds per million original attempts, N then P. The excess subtracts the control total from the free rate on the same input. The last column compares the free terminal rate with the **entire** first upper probability, even without requiring a gap at that earlier stop.

| d | Receiver | First → second | Free | Early no and success | Free excess | Free / first |
|---:|---:|---:|---:|---:|---:|---:|
| 6 | 1557806201 | 12 → 16 | 2,837 / 5,593 | 1,838 / 3,501 | 850 / 1,738 | > 7 |
| 7 | 1557806203 | 13 → 17 | 1,875 / 3,780 | 1,294 / 2,542 | 503 / 1,053 | > 9 |
| 15 | 1557804683 | 28 → 32 | 31 / 70 | 26 / 60 | 3 / 9 | > 39 |
| 16 | 1557804680 | 29 → 33 | 17 / 40 | 15 / 34 | 1 / 4 | > 40 |

Thus a delayed separation survives a recorded early miss. On unobserved copies the two alternatives interfere constructively. At d=6 an absolute error below .000425 on each of the two total frequencies resolves the excess. The control cannot supply a history of the unmeasured release.

## 1 · Why two places suffice

Pull the terminal question back through the contacts, growing its four-place prefix by one whenever a comparison crosses its inner boundary. At the end of count two the prefix consists of the d initially vacant places and the first **two** original places. This holds on all four schedules, including the earlier control question. The first two counts precede the first outward exchange and act on the original ten just as in their closed release.

This reduction needs care because the electric price includes every cut. Each retained question preserves the total inventory of its prefix, initially because it reads occupancies. The boundary cut is a function of that total and the fixed entering cut. Thus it commutes with the question. All deeper electric phases and turns internal to the omitted suffix commute as well. A turn across the boundary enlarges the required prefix by one and preserves its new total. No assumption of independent colours or random phases is used.

Consequently after the first two counts the response can be computed using only the exposed pair with the d vacant places. At least one of the pair must be an upper. There is then at most one positive in the retained interval, so turns of two positives are absent there. Keep both orders of the input pair coherent for each identical remaining word and colour component. Sum probabilities over the omitted alternatives. During this reduced calculation keep the original appointment times, even when a visit lies entirely outside. The independent test keeps two extra inward comparisons live on smaller preparations with arbitrary coherent orders and checks the full probability matrices.

## 1 · Why the second rate grows relative to the first

There is also a bound for general longer paths with the outward priority at place 0 and one appointment per link per period T, [as before](front_gap.md#1--remove-the-first-upper-in-a-comparison-calculation). Write tⱼ for the first possible arrival at place j and hⱼ=tⱼ+T. Let h₀ denote the inward contact of place 0 between t₁ and h₁. Number places outward. Put

    α=(1−i)/2,    β=(1+i)/2,    r=|β|=1/√2.

Let X be the launch component with an upper at 0, with that upper replaced by a vacancy. Its norm squared exceeds .0188 on both input families. Let W evolve this comparison to h_d without monitoring. From the actual upper output at h_d erase the endpoint upper for comparison, an isometry on that output. The resulting amplitude equals

    βᵈ [(α + dα²) W X + R],      ‖R‖ < 9.4 ‖X‖.

Here is the path expansion. It is a sum of amplitudes before squaring.

1. If the first upper arrives at t_d, it has only the final contact at h_d left. With a vacant neighbour it stays with amplitude α. If its first failed transfer was instead at tⱼ, it stayed with amplitude α. It must now retain the upper on the inward contact at hⱼ₋₁ and advance at every remaining h appointment. With a vacant inward neighbour that retention contributes another α. All d transfers are across vacancies. Missing any required second chance prevents arrival. For an empty neighbour at the indicated contact these contributions equal their stated coefficients times the evolution with the upper removed, since every electric reading agrees.
2. Bound the cost of replacing the actual inward contact by scalar retention times the comparison evolution. Before hⱼ₋₁ the other stocks can reach the inward neighbour only by j−1 consecutive earliest transfers from the next original place. Their amplitude there is bounded by rʲ⁻¹‖X‖ by the [single-contact bound](front_gap.md#1--bound-coherent-motion-of-the-followers). For j=1 use ‖X‖. For retention at the endpoint the bound is rᵈ‖X‖. On this occupied part the actual retained map is a contraction and the scalar comparison has norm r. The difference is at most 1+r. After retention, the required outward transfers always see fresh vacant targets. The follower cannot overtake the upper. Factoring out βᵈ, summing the errors therefore costs at most

       (1+r)(rᵈ + r Σⱼ₌₁ᵈ rʲ⁻¹) ‖X‖ ≤ (1+r)r/(1−r) ‖X‖.

3. With no original upper at 0, the first possible upper must enter 0 at h₀ and make d more consecutive transfers. It may encounter the earlier non-upper. Each required transfer still has norm at most r. After factoring out βᵈ this term costs at most r on a unit launch. The two error bounds sum to less than 9.4‖X‖.

For example a single upper entering an empty N corridor from the outer of the two exposed places gives exactly βᵈ(α+dα²). Entering from the inner gives βᵈβ. The tests check the complex amplitudes.

For a g-place gap let q bound the probability, on normalized W X, of any stock at or beyond place d−g. At h_d that link has had at most g repeats after its earliest appointment. The [follower estimate](front_gap.md#1--bound-coherent-motion-of-the-followers) gives q ≤ (4/5)^(d−g) 8^(g−1), capped at one. The ratio of the free terminal gap probability to the first upper probability is at least

    max(0, √[1+(d+1)²] √(1−q)/2 − 9.4)².

The corresponding upper bound is (√[1+(d+1)²]/2 + 9.4)². At d=446, g=37, observer 1557807085 at count 1,528 has a joint probability **over 45,000 times** the first upper probability. On any such sequence of paths with g=floor(d/12) the ratio divided by d² tends to 1/4. This is a conditional statement about extending a family of finite guides. The pinned path ends at d=446.

**The absolute rate still tends to zero** at these two stops because the first probability carries 2⁻ᵈ. Neither this calculation nor the free measurement proves permanent escape. The later spread of the remaining probability, binding energy and proper separation are open. A finite gap among the mobile nine has no bearing on persistence of the [separately prepared quartet](../row_04/SCOPE.md).

## Numerical scope

The [receipt](delayed_gap.json) gives trillionths for each line and their equal sums with relative phases 1 and i. Use the [same launch and propagation allowances](free_pair_gap.md#numerical-scope). For each effect M the four probabilities determine its two-dimensional Hermitian matrix. With 10⁻⁸ allowed per probability the matrix error is at most 4×10⁻⁸. The additional launch map norm allowance δ=10⁻⁵ costs at most 2δ√(λmax(M)+4×10⁻⁸)+δ² by applying the terminal amplitude map before squaring. Apply these allowances separately to each term. The test checks the minimum eigenvalue of each difference, including the free effect minus the claimed multiple of the first effect. These are sensitivity budgets for simulated preparations.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_13
.venv/bin/python -B -m "$m.delayed_gap"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_delayed_gap"
~~~
