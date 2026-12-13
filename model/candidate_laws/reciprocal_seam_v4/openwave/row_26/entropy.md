# Which entropy follows the work of a released pair?

**An observer who knows the launch but leaves the age unresolved can recover a positive first entropy response to the work of a mark.** On each of six independently prepared contacts two ways of measuring that response give 0.00003474557 nats per unit probability of a mark. Forgetting the launch as well can make the response zero. Extending the same rule to the successive active generators of a junction fails.

[Receipt](entropy.json) · [Native calculation](entropy.py) · [Independent tests](test_entropy.py) · [Work meter](screening.md) · [Mark](../row_19/shared.md) · [Regional test and rest mass](../rest_reference/stress.md)

## What observers repeat

Take the [six contacts and fixed exterior](screening.md#which-records-are-compared) of Level 202 radius 7,904, release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. These are simulated follow-ups. Begin with 1553752919 and 1553752917. In low the donor holds the colour, in high the receiver holds it. At matched count one, optionally leave a distinguishable stock record with the receiver. Include both answers in their actual proportions. Neither the mark register nor the choice of later delay belongs to the pair being compared.

1. Measure the low transfer rates P₁ and P₂ on separate uninterrupted releases. Set C = P₂/(2P₁)−1. For each fresh pair independently wait another zero, one or two matched counts after count one with probabilities (1,−2C,1)/(2−2C). This needs −1 < C ≤ 0. The middle probability is about .000027289. The holders can keep timing records outside the pair. They compare the specified mixture without sorting the pair outcomes by age.
2. Compare the unmarked low reference to an independently timed copy. Read the odd sign of exchanging the **two complete copies**, including the electric link. This uses a supplied coherent detector. On pure trial inputs x and y the odd rate is ‖x⊗y−y⊗x‖²/4. For a reference R and test T the rate is (1−tr RT)/2. The whole-copy sign and the one-contact sign used to weigh work are different instruments.
3. Change the reference alone to high or a fair unlabelled mixture. Keep every attempt. The same procedure gives the table on each of the six contacts.

| Reference | Low | Low marked at one | High |
|---|---:|---:|---:|
| Low | .249991313643 | .249999999935 | .250008686357 |
| High | .250008686357 | .250000000065 | .249991313643 |
| Fair | .250000000000 | .250000000000 | .250000000000 |

The first difference is **8.686292 per million**. With exact timing weights and absolute error 10⁻⁶ per terminal rate it remains positive. Errors of 10⁻⁸ in P₁ and P₂ change the middle delay probability by less than 4 × 10⁻⁸ by monotonicity and the four endpoint checks. The total variation per draw is the same as the middle change. Two independent draws per rate therefore add less than 1.6 × 10⁻⁷ error to the difference. These are requirements on the instrument. The exact differential below uses the ideal weights.

## Why the gain is fixed on this preparation

Use angular work per continuing count. On the two words let H be the [measured contact generator](screening.md), g = π/4, χ = 1/108, μ = g + χ/2, w² = g² + χ²/4, J = (H−μI)/w. Then J² = I. On the calibrated short branch C = cos(2w), z = χ/(2w) = √(1−2P₁/(1−C)) using the independently checked sign of the electric term. The three waits remove just the oscillating term since

    1 − 2C exp(2iw) + exp(4iw) = 0.

This gives the uniform long-delay limit with finitely many stops. Two different integer waits cannot cancel the oscillation using just the available stops 0, 1, 2 since no pair has opposite phases. Waiting is part of the preparation. It does not follow from the clocks losing resolution during settlement.

The low reference after this averaging is R = (I−zJ)/2. Its two positive probabilities give −log R = constant × I + βH, with β = atanh(z)/w ≈ .007505099. The value follows from the launch and two transfer rates. At R the first variation of entropy on **every trace-preserving direction** obeys

    dS = −tr(dR log R) = β d⟨H⟩ = 4 atanh(z) dPr(odd copy sign) / z.

In the last expression hold the first copy fixed. This is local in the variation. It does not equate finite entropy differences to finite work. In particular two unmarked launches have equal entropy and opposite tilt.

Apply the [unread mark](../row_19/shared.md) with probability t at count one, before averaging. At zero the right derivative of work is χP₁ ≈ .0046295951. The ideal entropy slope is βχP₁. The two-copy calculation uses the full registered turns and gives the same slope by the last expression. The mark changes the later averaged tilt from z to z(1−2P₁). A mark **after** age averaging is a different preparation. For a two-sided mathematical derivative extend the mixed pair line locally about the full-rank R. This extension supplies no physical two-sided volume variation.

On a product of six independently averaged low references, −log of the product is a constant plus β times the sum of the six generators. Thus the first variation also holds for correlated perturbations of that reference. One common random wait could preserve coherences between exchanged energy labels. These six trials demonstrate no simultaneous interaction across the six contacts. A high reference gives the opposite gain and a fair one gives zero. Selecting a physical reference for a region remains essential.

## A junction distinguishes the active prices

Use the first two contacts of [the neutral probe](../row_27/neighbour_phase.md) on its low source. Hold the colour at 919 while the upper has three available seats, 925, 917 and 950. All fields on the three live links are zero in these alternatives. The first two generators on this space exchange 917 with 925, then 917 with 950. Compare the normalized sum and difference of the first two seats. On these two probes the first price difference is −2g and the second is zero. A single entropy differential cannot equal a nonzero multiple of each price differential on every direction.

Even transporting the reference through the first visit cannot fix this particular demand. A full-rank reference giving the all-direction relation must have logarithm equal to a scalar minus β times the first generator. That reference is preserved by the first visit. The second generator has a different off-diagonal entry. The obstruction leaves measurements at whole sweeps, other registers and the work of changing contacts open.

The entropy comparison supplies a possible material reading. It does not identify proper volume, a calibrated regional modular kernel, stress or a measured geometry. The separate [three-radius check](../rest_reference/stress.md) tests the simplest extension of this reading.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
python -B -W error -m "$p.entropy"
python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$p.test_entropy"
~~~
