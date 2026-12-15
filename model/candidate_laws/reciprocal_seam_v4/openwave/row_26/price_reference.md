# Can the two end reports price an interior action?

**Yes, for two successive visits on the four interior holders.** The mean of two ordered scores is exactly the sum of the active exchange prices at two consecutive visits, in units of the odd gap. The [end comparison](exterior_balance.md) measures this same number on separate launches with 288 and 480 active. With every holder active the same number is a signed sum of prices. Some weights must be negative on that schedule. Neither detector requires changing the duration of a visit.

[Source and labels](exterior_balance.json) · [Local price detector and calibration](price_cycle.md) · [Independent comparisons](test_price_reference.py)

## 2a · What changes when 291 and 481 change their question?

Use the same Level 4 follow-up on 288–291–290–481–483–480, numbered 0 through 5, release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. Use the [ordered reference](exterior_balance.py) for both overlapping triples. Add the [sum or difference pointer](../row_19/shared_pointer.md) on 291 and 481 and pool all reports.

On the interior trials hold the two ends fixed and release the four interior holders. A serves a=12 and c=34. B serves b=23. Count continuing records from release including waits. For the A input start with the named preparation. For the B input supply its inverse image through A, so that the named preparation occurs immediately after the first visit. This is a separate preparation setting. All subsequent contacts follow their ordinary priorities.

Use fresh trials for [one-holder repeats](price_cycle.md) at each visit. Write h=pₐ+p_c. Read h(0), p_b(1) and h(2) on the successive visits A,B,A. The switch debit W₄=h(2)−h(0) compares like matchings. The sum p_b(1)+h(2) is an integrated exchange price. Those are distinct measurements even when their changes happen to agree.

| Input | Question | p_b(1) | h(2) | W₄ | Mean score |
|---|---|---:|---:|---:|---:|
| A | Sum | .275710849 | .549705169 | −.071321112 | .825416018 |
| A | Difference | .299694891 | .559951416 | −.061074865 | .859646307 |
| B | Sum | .310513141 | .514902877 | −.106123404 | .825416018 |
| B | Difference | .310513141 | .549133166 | −.071893116 | .859646307 |

For either origin the mean changes by **.034230289**. For A this is also the pressure change at 290 since both starting active prices are unchanged between questions. A B-origin pressure there needs an additional outer triple. The agreement of the means across origins is specific to these preparations. Subtracting the −i moving launch from the +i launch gives −1/2 at A and +1/2 at B. Dephasing the shared pointer memory before writing makes the two questions give identical interior inputs.

On separate six-holder trials use the two mismatches and the 1,4,1 mixture of end comparisons. Call the unconditional probability of both mismatches and a pooled match F. Counting every trial gives the mean score as 17−432F. The pointer change thus predicts a drop of .000079237 in F. Absolute error ε per local repeat rate gives at most 12ε in the mean. Error δ on F costs 432δ. For instance ε=.0001 and δ=.00001 resolve the contrast by either route. The tests compare the predicted probabilities for all twelve settings with the saved end reports and interior labels.

## 1 · Identity and action

Write H=Pₐ+P_c for the sum of odd projectors and T for the middle turn. At the B input the two ordered scores are P_b+2T†PₐT and P_b+2T†P_cT. Their mean is exactly P_b+T†HT. At A the mean equals this same operator pulled back through A. Indeed the [two face equations](pair_pressure.md) give the A mean as S+pₐ(0)+h(0)/2. Substitution of the [native switch formula](price_cycle.md) yields W₄+p_b(1)+h(0), as claimed. The two operator identities are checked on all 81 interior colour columns.

For a common dimensionless exposure τ on B and the following A, write the exchange part of their product as

    U(τ) = exp(−2igτH) exp(−2igτP_b).

At τ=1 direct differentiation gives iU† ∂τU = 2g(P_b+T†HT). The equal-colour electric term adds a common 2×29/108 on the enrolled links. It cancels from contrasts. Thus at the native point the source action derivative for this exposure is determined by the two measured prices. Its multiplier 2g has the independent [same-link calibration](price_cycle.md#independent-rate-on-the-same-links). This implication uses the specified exponential interpolation. No interpolation is needed for the two-price identity.

## 1 · Keep all six holders live

Index visits from the first B after the named input. For an A input, first run A normally. On B, A, B the three sets of active links are 01,23,45 then 12,34 then 01,23,45. Write d=p₀₁+p₄₅. On fresh trials the mean ordered score at either input is

    q̄ = p_b(0) − d(0)/2 + h(1)/2 + d(2).

This follows by substituting the [six-holder price formula](price_cycle.md) into the face identity above and shifting the origin by one visit. Removing the first A from both sides by its inverse gives the B identity. The [test](test_price_reference.py) checks each on all 729 colour columns. Absolute error ε per repeat rate gives a bound of 20ε on this sum.

To read this as a derivative, vary the active exchange factors at each visit from Tₑ to exp[−2ig(1+s wₑ)Pₑ]. Use weights in the stated link order

    B  (−1/2, 1, −1/2),      A  (1/2, 1/2),      B  (1, 0, 1).

Leave any earlier A and the electric terms unchanged. Disjoint generators commute at each visit. The product rule for iU† ∂ₛU at s=0 pulls each weighted odd projector back through the preceding turns. Their sum times 2g is exactly the desired derivative. This is a specified variation of the action at the native point. Each coefficient of 1+s wₑ stays positive near zero. A negative weight means a shorter comparison as s increases.

### Why shortening is necessary on this schedule

Consider any fixed nonnegative weights on active exchanges at any finite number of future visits. Keep every turn live in the unperturbed experiment and require the same mean for every input, with the all-equal blank subtracted. A single marker already rules this out.

In the incoming B frame launch a sharp marker at 0 or 5. Both have q̄=0. A preceding A, when present, leaves either launch unchanged. A weighted sum of odd rates can vanish only if every positively weighted contact has zero odd rate on **both** launches. At a contact that rate is half the squared difference of the two incoming amplitudes.

After t visits from B multiply each marker amplitude by (1+i)ᵗ. The results are Gaussian integers. Reduce them modulo 1+i, so i=1 and 1+1=0. Both outputs of a contact now equal the sum of its two inputs. Waits give zero. Thus the vector of differences at active contacts is updated by adding the two neighbouring contact entries modulo two, taking missing entries as zero. For launch 0 the nonzero contact indices, numbered by their left sites, are

    {0} → {1} → {0,2} → {3} → {2,4} → {1} → …

The repeated set closes a period of four. Launch 5 reflects these sets. Together they cover every active contact after the first B. Only the middle of that first B and the two links of an earlier A can have positive weights. Those A projectors commute with A itself, so in the incoming B frame all remaining matrices have zero entry between marker sites 1 and 3. The required P_b+T†HT has entry −(1+i)/4 there. The binary cycle and the matrix entry are checked independently.

There is a finite resolution version. Through visit t=L, each contact excluded by the cycle has rate at least 2⁻ᴸ⁻¹ on one of the two sharp probes. If both errors are at most ε, the sum of those weights is at most 2ᴸ⁺²ε. Each pulled-back projector contributes at most 1/2 per unit weight to the off-diagonal entry. Test also the two normalized markers |1⟩ ± exp(3πi/4)|3⟩, whose contrast divided by two reads the component of that entry along the required phase. With the same error limit on these two means,

    ε ≥ (√2/4)/(1+2ᴸ⁺¹).

For L=2 this exceeds .039 in score units. For an A origin prepare the inverse-A images of the two phase probes. The bound decreases with the horizon. The exclusion concerns exact equality for every input and fixed weights, allowing any finite horizon. It leaves open restricted input families, extra operations and different contact schedules.

## 2b · What the entropy ceiling prices

Relative to the [ordered reference](exterior_balance.md), the mean interior entropy change obeys ΔH ≤ β Δq̄, with equality to first order at the calibrated reference. This follows from nonnegative relative entropy of each ordered label distribution against its Gibbs reference. Therefore its first variation prices the two-visit action above, or equivalently the signed exposure on the full guide, at β/(2g) per angular unit. The positive interior expression and the signed all-live expression have different operational conditions. The entropy ceiling alone cannot identify a uniform forward clock change on the six-holder guide. A conversion to proper time, length or area still needs an independent comparison on the same variation.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_price_reference"
~~~
