# What do the two contacts do together?

**A time-independent action for the whole sweep needs a term that changes all three labels together.** This holds on all twelve catalogue settings, however many whole turns one adds to the frequencies. Keeping the two contacts in order already produces that term. No new interaction or counter is needed in the repair law.

[Terminal counts](three_way.json) · [Calculation](three_way.py) · [Interval checks](test_three_way.py) · [Entry lookup](../rest_reference/energy_index.md) · [Local comparison](../../SPEC.md#the-local-comparison)

## What a holder can distinguish

Take the [same 164,592 eligible releases](../slice202/long_13952.md), six preparation classes with two gate settings each. Release `20261203-electric-seams-v1`, Level 202 radius 13,952, seed 2026120202, manifest SHA-256 `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`. The archive supplies the holders and priorities. The field, isolation, coherent preparations, phase reference and continuing records are supplied on simulated copies. Two matched local counts, waits included, make one sweep. For panel 00 use A, H, B = 1442341204, 1442341236, 1442341207.

Take the sharp arrangement x in A,H,B order. Form y by moving B's label to A, A's to H and H's to B. Include every electric write. Compare (x + i y)/√2 and (x − i y)/√2 on fresh copies. At launch all three matter labels differ between x and y. Any single reading that leaves even one of those label registers untouched has zero cross term. In particular each visit price, tested separately **at launch**, gives the same mean for the two signs.

Let the two contacts run freely. At count ten A asks only whether it carries the lower. A record of which arrangement was chosen at launch would make both sign trials identical. No such record is made.

| Panel 00 | Sweep price above its lowest line | Conserved duration response per sweep | Probability of lower at A at count ten |
|---|---:|---:|---:|
| Sharp | 1.591132 | 1.737463 | .713423 |
| Plus | 1.787521 | 1.885384 | .556155 |
| Minus | 1.240742 | 1.431439 | .379663 |

The table gives source predictions. Prices are in radians per two counts. The middle column uses the unshifted [duration convention](lapse.md), twice P. Only within-column differences have the same reference. Across all settings the two signs differ by over .546 in the bounded sweep price, over .448 in duration response and over .028 in the predicted terminal probability. On four settings the same charge test at count two would miss the difference. The choice of count ten is exploratory.

## A bounded action from the source

Write h₁,h₂ for the visit generators, U = exp(−ih₂) exp(−ih₁), and V for the electric price over both links. Each visit lies between min V and max V + 2g. The sum window [2 min V, 2 max V + 4g] has width less than four radians. This fixes a unique K satisfying exp(−iK) = U with all lines in that window.

To see existence without picking a phase cut, replace hⱼ by d hⱼ along 0 ≤ d ≤ 1. The lifted angle derivative is a mean of h₁ + exp(id h₁) h₂ exp(−id h₁). At a crossing take the compression to the coincident subspace for the one-sided slopes. All slopes stay in the sum window and every angle starts at zero. Alternatively check the [six enclosed lines](../rest_reference/beat_test.py) directly. The interpolation defines a calculation from the source. No fractional visit is prescribed for the holders.

The finite Lagrangian i(ψ†ψ̇−ψ̇†ψ)/2 − ψ†Kψ in sweep units therefore reproduces whole-sweep records on these six arrangements. The actual visit action still gives the intervening records. The bound uses the calibrated contact generators and their phase standard. Whole-sweep observations alone cannot select it. Adding one turn to the largest line preserves all integer-sweep returns while changing the sharp mean by over .5 on every panel. A common price per conserved stock drops out of all the excesses. This experiment measures neither a rest mass nor a universal rate in seconds.

## Four conditional frequencies

Exchange the neutral upper and the vacancy everywhere, with the required writes. Call this involution M. It commutes with both visits. In each sign of M the three distinct calibrated angles t give the three equations

    a + b cos t − c sin t = t − t₀,

where t₀ is the lowest line of that sign. Three distinct points on the unit circle determine the coefficients. Use the [signed analyser](../row_02/launch_floor.md) for M and a calibrated interference comparison of one sweep against bypass in each sign. The two port frequencies r,s give 2r−1 = Re⟨U⟩ and 2s−1 = Im⟨U⟩. The sign alternatives each have weight 1/2 on all three test inputs. Average t₀ + a + b(2r−1) + c(2s−1) over them, then subtract the lowest of all six lines. No eigenvector or later charge frequency goes into this estimate.

The receipt uses 2²⁷ simulated Bernoulli trials per conditional setting and separately at the terminal charge stop. Conditional on the source calibration, Hoeffding and a union bound over 180 frequencies give a joint 99% radius below .000198 per frequency. The decoder propagates the radius with the absolute coefficients, allowing 10⁻⁸ for numerical error. The two sweep price intervals stay apart by over .544 throughout. Independent whole-visit charge trials agree with the predictions. The duration column uses the earlier finite filter, with no new sample claimed. The probabilities concern simulated follow-ups, not natural event frequencies among the issuers.

## Why no choice of whole turns removes the three-holder term

The six lines are distinct even across the two signs. Every conserved Hermitian reading commutes with M because it is diagonal in those six lines. In each sign it lies in the real span of I, Re U and Im U by the same interpolation. Here Re and Im mean the Hermitian parts (U+U†)/2 and (U−U†)/(2i).

Order the arrangements as the three cyclic rotations of x followed by their M images, using the lower's position to index each triple. In this basis the diagonal three-by-three blocks of a conserved reading are both (K₊+K₋)/2. Any sum of terms each leaving at least one matter holder untouched must give zero off-diagonal entries in these blocks. The condition allows arbitrary field factors, long-range pairs and diagonal costs.

Take the three complex upper entries of Re U₊, Im U₊, Re U₋, Im U₋ as four real six-vectors. Their Gram determinant exceeds 3.5 × 10⁻¹⁰ on every panel. The [interval calculation](test_three_way.py) rebuilds the rotations from the two integer fields and checks the determinant by its 24 signed products. In a sign block the visit swap is the signed transposition of the two lower addresses. The inactive address therefore gets a 2g exchange cost in the minus block only.

All four coefficients must vanish to make those entries zero. Only I and M remain. Neither can move the lower, even after exponentiation. This rules out every autonomous pair sum on the closed six arrangements, including generators with different windings on different lines. It permits the registered time-ordered contacts, extra apparatus with its own memory, and descriptions retaining only a subset of readings. A single observed sign contrast alone would not prove the exclusion.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave
.venv/bin/python -B -m "$m.consensus.three_way" --mounted
.venv/bin/python -B -W error -m pytest -q --pyargs "$m.consensus.test_three_way" "$m.rest_reference.beat_test"
~~~
