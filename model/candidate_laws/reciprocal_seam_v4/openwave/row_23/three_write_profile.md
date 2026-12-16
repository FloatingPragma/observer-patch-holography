# Read all six exchange means in three writes

**2a · Eleven terminal odd probabilities recover the launch profile on every three-upper input**, including moving and coherent preparations. Five settings suffice when disjoint links can be read together. Both costs are sharp among terminal adjacent sign measurements through write three, even retaining their joint outcomes.

[Calculation](three_write_profile.py) · [Coefficients and rates](three_write_profile.json) · [Registered checks](test_three_write_profile.py) · [A moving example](../row_26/layer_current.md)

Use the [six named holders](../row_26/offset_inputs.json) of 1235, 1544 or 21352 in order, Level 202 r13952, release 20261203-electric-seams-v1, seed 2026120202, shot 0, manifest SHA-256 da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07. These are simulated follow-ups. Use neutral 4 and vacancy, three of each, and fixed zero fields. Start before B = (23,45), followed by A = (12,34,56), then B. Each holder counts continuing writes including waits from matched release. At the chosen cut stop on fresh copies, with no earlier questions. The supplied analyser resolves odd versus even exchange on each listed pair. Keep every answer.

| Writes completed | Pairs read together |
|---:|---|
| 0 | 12, 56 |
| 0 | 23, 45 |
| 1 | 12, 34, 56 |
| 2 | 23, 45 |
| 3 | 12, 56 |

Let pᵢⱼ(t) be the odd probability. In the units of [ordered exchange](neutral_balance.md), the launch readings are

    q₁ = 2p₁₂(0)
    q₂ = p₂₃(0) + 2p₁₂(1)
    q₃ = p₂₃(0) − p₄₅(0) + p₃₄(1) − p₅₆(1) + p₄₅(2) + 2p₅₆(3).

Reflect indices i ↦ 7−i for the other half. The [local balance](neutral_stress.md) exchanges q minus the upcoming active odd rate across each idle link. Explicitly, if dᵢ(t) is that rate, then qⱼ(t+1)−dⱼ(t) = qᵢ(t)−dᵢ(t) across idle ij. Follow 2→1 or 3→4→5→6 and use the end formula on arrival. The calculation checks all six identities on the entire input space. Independent exponentiation verifies every matrix element on all three registrations.

In the moving example above, the first nine means agree. The last two are 7/64 and 23/64, interchanged on reversal. Thus q is (¼,½,5/4,¾,½,¼) or its reflection. Both totals are 7/2. The rightward current J₃₄ = q₃−q₄−p₂₃(0)+p₄₅(0) is +½ or −½. For simultaneous absolute errors bounded by ε per probability, summing absolute coefficients gives errors at most (2,3,7,7,3,2)ε on q, 16ε on its total and 10ε on J₃₄. These deterministic bounds allow correlated errors. Errors below 1/20 suffice for the current sign in this trial.

## 1 · Why the last two readings matter

On the 20-word space write the 20 possible sign effects back at launch. Seven repetitions arise because each active turn preserves its own odd projector. Clearing dyadic denominators and stacking real and imaginary parts gives these integer ranks.

| Last allowed cut | Distinct singles plus identity | Also include six launch q effects |
|---:|---:|---:|
| 0 | 6 | 10 |
| 1 | 9 | 11 |
| 2 | 11 | 13 |
| 3 | 14 | 14 |

Every joint outcome on disjoint pairs expands into products of odd projectors and the identity. All 28 products of degree two or three together with the identity have rank 23. Adding the 13 distinct single effects gives rank 36. Hence the coefficient of each single is unique even modulo all the products. Every one of the eleven used here occurs with nonzero coefficient. Missing one leaves a Hermitian difference orthogonal to all available effects and the identity but visible in q. Adding and subtracting a sufficiently small multiple from the uniform input then gives identical records with different profiles. This also excludes nonlinear recovery from these probabilities.

Both end pairs are needed at 0 and 3. Each window {0,1} and {2,3} needs at least two settings, since each end clashes with its adjacent crossing. With exactly two per window the inner cut is either unused or has one setting containing both crossings. Either way 34 cannot be measured at 1 or 2. The explicitly prepared moving arms agree on every allowed joint sign law through 2. This timing lower bound assumes no intermediate measurements, later stops, overlapping or alternative analysers, or preparation restrictions.

**Scope.** The recovered quantities are exchange readings on this neutral sector. A calibrated physical energy, probe scale and change of coupling with scale remain separate comparisons.
