# Which subdivisions of a pair reading preserve the sign?

**For ψ against the correlated reference, the answer depends on who supplies the mark.** Averaging three colour orientations suffices for every positive subdivision confined to the terminal pair. One extra observer can reverse the sign, even after averaging over every common colour rotation.

[Checks on all slots and the spectator](test_pair_marks.py) · [One-marker comparison](odd_marks.md) · [Source and sign assumptions](shell_signs.md)

## 2a · Pair readings only

Use the same simulated [Level 4 release and ψ](stationary_pair.md) on 291–290–481–483–480. Number the holders 0 through 4. Use the [eight local settings](contact_tensor.md) on fresh copies with fixed exterior. Two settings occur twice. Each terminal comparison resolves the pair into symmetric and antisymmetric channels. Retain all trials. The change in odd probability is

    Δp = (0,0,1,2,1,2,0,0)/6

at A and in reflected order at B. These are also slopes at zero unreported admixture of ψ.

Let M be any one mark's effect on the two holders just before that final sign report, with 0 ≤ M ≤ P, the odd projector. This includes a resolved odd eigenchannel. Use that same instrument in three orientations obtained by cycling the three colour labels together. Average its **unconditional** frequencies equally. Do not adjust weights using orientation or earlier records. Then

    ΔPr(mark) = Δp tr(M)/3 ≥ 0.

Indeed M is supported on the odd space. Its three antisymmetric colour pairs have different counts of each colour. The prepared ψ has fixed counts, every exchange preserves them, and the reference commutes with all common diagonal colour phases. Thus after ignoring the other holders the odd block is diagonal in these three pairs. Cycling permutes the three entries transitively. Their averaged difference is the scalar Δp/3. The counts are used only to prove the identity. Observers need no census.

The averaging matters. On 291–290 in the launch basis the odd mark on colours 2 and 3 decreases from 1/9 to 1/10 while total odd probability stays 1/3. Under a common unreported cycle of all five initial colours the same proof works for an arbitrary fixed terminal analyser without changing the unrefined signs. The entropy of another register need not be preserved by that preparation change.

## One extra reported colour

At A take slot 5. Use the isolated analyser turn on 481–483 before resolving 290–481. On an odd answer record the two distinct colour labels of its antisymmetric channel. Have 483 also report its colour. Use the same uniformly chosen one of the four [common bases](../consensus/volume_response.py) for both measurements. Compare whether 483 reports **either** of the two labels. No extra turn occurs. All probabilities below include the prior probability of odd, with every even result retained in the denominator.

| Outcome | Reference | ψ | Change |
|---|---:|---:|---:|
| Odd | 1/3 | 1/2 | +1/6 |
| Odd and repeats a label | 2/9 | 1/6 | −1/18 |
| Odd and supplies the missing label | 1/9 | 1/3 | +2/9 |

To see this, identify each normalized antisymmetric pair with the conjugate of the missing basis vector using the alternating tensor. A common change of basis adds only a determinant phase to that correspondence. Let Q be the totally antisymmetric projector on the triple 290–481–483. The four-basis average for the missing label is the sum of twelve conjugate-ray times ray projectors divided by four. The [second moment](first_replies.md) gives (P⊗I+3Q)/4 by transposing its first factor. Hence the repeat effect is 3(P⊗I−Q)/4. Both effects commute with every common colour rotation. Q also commutes with the preceding turn on 481–483. Its probabilities before that turn are 1/27 and 5/18 respectively, checked by integer contractions of the [reference](contact_kernel.json) and [two launch vectors](test_stationary_pair.py). An absolute error below 1/36 in each repeat probability preserves the sign.

**2b · Scope.** The pair result transfers to nonnegative sums of those pooled marks with fixed coefficients. It cannot justify a positive spatial source if assignment to a region can depend on even one further colour report. Neither comparison identifies a mark with a radial cell, establishes proper volume or measures gravitational pull.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_pair_marks"
~~~
