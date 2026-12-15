# Which comparison keeps three marks together?

**Three free waves can copy both the translation reading and the complex sweep return.** A single additional mean, the sum of local exchange signs, excludes every independent split, including a single and any interacting pair governed by the same neutral exchange rule. On a repeating line the same readings guarantee more than **35.84%** probability of both neighbouring separations being at most 34 links at any chosen write. The guarantee applies even if only the two decisive means are known. It does not assume that a moving packet retains its prepared shape.

[Readings](three_overlap.json) · [Calculation](three_overlap.py) · [Checks](test_three_overlap.py) · [Lean bounds from the price floors](ThreeOverlap.lean) · [Two-mark result](../row_04/pair_pole.md) · [Bound internal modes](relative_binding.md)

## 2a · Fresh terminal readings

Use the [rounded finite launch](../../research/strings/FINITE.md#specified-finite-amplitudes) at N=3 on 64 sites, plus two blanks on each end, numbered 0 to 67. Use neutral uppers against vacancies, zero flux, parked exterior, alternating v4 half exchanges on 01,23,… then 12,34,… . Each holder counts continuing writes from release including waits. The supplied arrangement has no reflections through the two writes used for the overlaps. Longer finite tests need more blank padding. This is a simulated preparation, with no claim of spontaneous formation.

* Compare idle coherently with translation right by two sites and with a full sweep. Retain all outcomes of a calibrated bypass, with both quadratures for the sweep. The real translation C is −.994670388. The sweep return is .798806462−.599959896i.
* On fresh copies compare the [local signs](../../research/tie_price/README.md#the-comparison) at each of 66 triples, reading from the active end. Add the odd probability on the first bond and twice the odd probability on the other after a half visit on the first. Their total Q is 1.335728397. These are two separate settings per triple, not a single binary observation.
* On other copies read all three upper reports without intermediate observations. At each of writes 0,1,2 the calculated rate of both separations at most 34 links exceeds .99999. The proof below concerns the much weaker rate forced by C and Q alone.

**Why the pair argument fails.** At K=acos C choose three free pitches p,p,K−2p. The single low angle is ω(k)=asin((1−cos k)/2), the high angle π−ω. Let h=π−Σω. The high return is exp(−ih) since a full turn drops out. The low return is −exp(ih). With p≈2.304107055 and low weight .0007647303 these two settings give the same complex return and real C. The exact solution sets h=asin(.599959896…) using continuity between p=K/3 and π, then fixes the real part by mixing. Repeated pitches are limits of separate free packets. Thus even adding the imaginary sweep reading leaves a free alternative to arbitrary precision. This control tests unrestricted splits, without assuming completeness of any two-mark bound bands.

## 1 · A bound on both gaps at once

Both Q and C survive each alternating visit on the repeating line. Orient each triple from the next active end as in the [sign conservation proof](../../research/tie_price/README.md#why-the-sum-survives). Cell translation commutes with either layer. At a given cell pitch K put c=|cos(K/2)|. The [translation and independent-fragment inequalities](../../research/tie_price/BOUND.md#translation-comparison) give

    Q ≥ 4(1−c)/3                    for any three neutral marks,
    Q ≥ 2[3−√(5+4c)]               for an independent split.

The latter includes correlations between the groups and all folded branches. The [mean bound](../../research/strings/FINITE.md) therefore requires Q ≥ 2[3−√(5+4√((1+C)/2))] on a wholly split ensemble. This exceeds the recorded Q by more than .100726.

**Use the same translation reading on every part.** Both floors are convex in c². At c=44/1029 on the first and c=11/196 on the second, their tangents have the same slope −b, b=343/22. The second inner root there is 16/7. Thus

    Q ≥ A − b c²,    A = 4028/3087    on every input,
    Q ≥ B − b c²,    B = 331/224      on a split.

The points were selected for these readings. Both inequalities hold over the full pitch range. Their common slope means we need only the combined mean of c², exactly (1+C)/2. No particular sharing of pitch between the parts is assumed.

**Separate possible fragments without measuring a gap.** Use the [three-component partition](../calibration/TRIO.md#turning-these-measurements-into-a-probability-bound) with one fewer guard vacancy. For the two numbers gᵢ of intervening vacancies and R=34, define three weights

    θᵢ = (π/2) clip[(gᵢ−1)/(R−1), 0, 1],
    f = (sin θ₁, cos θ₁ sin θ₂, cos θ₁ cos θ₂).

Multiply the amplitudes at the chosen stop by each weight. These are three mathematical components of one preparation. Their squared norms sum to one and the weights commute with cell translation. In the first component g₁≥2, so no three consecutive sites touch both groups at that gap. Extending the ordered addresses by zero into the independent single and pair spaces preserves the price form on this support, including all diagonal terms at its edges. It also preserves joint translation. The second component similarly splits at g₂. The third component has squared norm h bounded by the probability of **both** separations being at most R links since it vanishes when either gᵢ≥R.

**Cost of the partition.** Between configurations x and y the summed price acquires the multiplier f(x)·f(y). The derivative of this unit-vector parametrization in the two angles has norm at most one. Thus the absolute change in the multiplier is bounded by π²‖g(x)−g(y)‖²/[8(R−1)²]. A nonconstant triple has off-diagonal magnitudes 1/√2 in the minority-position basis. For each mark the sum of squared possible move lengths d² over its three containing triples is at most 5+2+5=12. The squared gap change is bounded by d² on either outer mark and 2d² on the middle one. A jump across another mark shifts two adjacent ordered positions by one and satisfies the same bound. The absolute row sum of all changes is therefore at most

    E = 48π²/[8√2 (R−1)²] = 3√2 π²/(R−1)².

Hermiticity gives the same norm bound. The [test](test_three_overlap.py) checks all local gap cases. Summing the two split inequalities and the unrestricted one on the three components yields

    Q + E ≥ (1−h)B + hA − b(1+C)/2,
    Pr(both separations ≤ R) ≥ h ≥ [B − b(1+C)/2 − Q − E]/(B−A).

This argument is linear in the input ensemble. For the recorded preparation the [rational calculation](three_overlap.py) uses π<355/113 and rounds √2 upward. It guarantees **.358413**. With absolute error .0001 on each complete mean use C+.0001 and Q+.0001, giving **.353324**. These are sensitivity requirements on calculated rates. The guarantee holds at each separately selected write on the repeating extension, or until boundary influence on a sufficiently padded finite guide. It gives no continuously observed trajectory, calibrated breakup work, charged constituents or proton and neutron identities.

Run `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_13.three_overlap` and the adjacent pytest module from the repository root.
