# Can a conserved price tell which way one cycle transfers work?

**Opposite pulses give identical frequencies for every conserved reading on the prepared sector. One pulse lowers the measured active energy over the cycle and the other raises it.** This holds separately for N and P, with the same companion, charge and three group answers. A change of phase branch, even one chosen separately on each line, cannot explain the difference.

[Predicted records](nine_cycle.json) · [Calculation](nine_cycle.py) · [Independent tests](test_nine_cycle.py) · [Companion ambiguity](companion_gap.md)

## The measurement

Take the [lowest stationary duration lines](nine_meter.md) on the ten holders from 1557806147 to 1557806862. This simulation uses the contact path of Level 202 radius 7,904, release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. Hold the companion at seat 9 throughout, an upper on N and a lower on P. Keep the electric wait on link 8, zero exterior and parked faces. Holders count their own continuing records including waits. Use four visits by left seat A (6,2), B (7,1,5), C (4,0), D (3), then switch back to A before any further visit.

At launch the two holders 1557806144 and 1557804672 apply the [reversible phase](../threshold_readout/nine_scale.md) P = exp(iθF₁) to their cut in thirds of e, without recording its value. Use θ = 0 or ±π/24. The phase setting, stationary preparation and clocks are supplied. The setting was chosen after exploration. After the impulse no drive other than the scheduled switches acts. This is a cycle of the apparatus settings. The outgoing preparation can differ.

Measure the [active generator](../../SPEC.md#switching-contacts) just before A, at launch and at count four. Measure squared cuts and odd exchange signs, including all writes, on separate copies. Every attempt counts. The impulse commutes with the initial generator H_A so its change in this reading is zero. Each visit preserves its own generator. The work W into the guide is thus both the sum of the changes at the four switches and the change of H_A. In angular units per continuing count,

    W = Δ⟨F₀² + F₁²⟩ / 108 + (π/2) ΔPr(odd on link 2).

| Trial | Electric contribution | Exchange contribution | W |
|---|---:|---:|---:|
| N, + | −.003248 | −.020629 | −.023877 |
| N, − | +.005915 | +.049616 | +.055531 |
| P, + | −.005822 | −.035122 | −.040944 |
| P, − | +.008821 | +.057994 | +.066815 |

The zero pulse gives zero on both. The receipt uses billionths, in N,P order. The three columns of each local report are the mean squares divided by 9 and 36 and the odd rate. Each switch lists the outgoing matching's odd rates followed by the incoming matching's, both measured at that stop. Multiply the difference of sums by π/2. An absolute error .0001 on each local entry changes W by less than .0004. The [full check](test_nine_cycle.py) separately exponentiates the registered generators on 113,400 literal colour orders and placements.

## Why the local measurement suffices

Let U be the sweep. Relative to the undisturbed return the output differs by U P U†. A commutes with P. In B only link 1 can affect the pulse. In C only link 0 touches this result. D is disjoint. Other electric waits commute since these exchanges update only their own cuts. Hence this relative operation acts solely within the first triple, preserving its total and every cut from 2 onward. Of the two exchanges in H_A only link 2 can have a changed expectation. The unperturbed return equals the launch up to phase, which gives the formula above. A second, opposite pulse immediately at count four would also commute with H_A, leaving W unchanged. All conserved-price claims below refer to the **single** impulse.

On fresh copies run the [three-group test](../row_13/nine_release.md) at count four. The relative operation preserves the number of positives in each triple. Where a triple has two, moving a weak label transports their ordered colour slots and interchanging the positives acts by their own swap. Both preserve the pair sign. Consequently each ordered three-charge and even-sign success rate is unchanged. The summed rates are .512631 N and .496628 P. Each exceeds half the corresponding layout rate by over .2089, excluding classical mixtures of the two-determinant assignments in that test. This is a terminal comparison with all misses retained. It does not assert that every trial kept a tag in flight.

## Why even all the conserved frequencies miss the sign

Work separately on each held signed sector with the [simple sweep spectrum](nine_internal.md#calibration-and-a-common-change-of-clock). In that sector the sweep can be made symmetric by a unitary change of basis **leaving F₁ unchanged**.

1. Use the [calendar factorization](../transfer/calendar.md#match-the-clocks-then-reorder-the-visits) with every visit centred instead at 2. The diagonal correction commutes with F₁. Each factor becomes the symmetric matrix Gⱼ = exp(−1.5iDⱼ) Jⱼ exp(−1.5iDⱼ), with Dⱼ = Fⱼ²/108 and Jⱼ the single joint turn. The held term gives a common scalar.
2. The [visit heights](../threshold_readout/reciprocal_clock.md) are (0,−1,−2,−1,−2,−3,−4,−3). Order the negative labels 2m+hⱼ for m ≥ 0 as a prefix Q. This prefix intertwines the corrected sweep with V = OE, even layer E followed by odd layer O. Link 1 occurs only in the last prefix layer, which is precisely O. Thus V†Q commutes with F₁, and replacing Q by V†Q still intertwines the sweeps.
3. Conjugate V by a symmetric unitary square root of E, obtained by choosing a root on each eigenspace. This also commutes with F₁. The resulting matrix √E O √E is symmetric. Its real and imaginary parts are commuting real symmetric matrices. Its lines therefore admit real unit vectors.

In this basis P and P† are complex conjugates. From any one line their amplitudes onto every other line are complex conjugates before applying U, hence equal in squared magnitude after any number of full sweeps. A conserved detector effect commuting with U is diagonal on this simple sector. **Every such terminal probability is identical for the two signs.** This includes all energy histograms from any Hermitian logarithm of the sweep. The comparison assumes no retained pulse label, extra coherent reference to the input, or access to a nonconserved readout. With an initial extra positive pulse, the minus choice undoes it while the plus choice gives original-line probability below .9. The single-line assumption matters.

Consequently a single prediction of W based only on these conserved frequencies has error above .0393 on one N setting and .0534 on one P setting, even with the stated endpoint allowance. Half the separation is the sharp minimax error for each pair. The exclusion concerns calibrated ideal launches. A near-line preparation can leak a small amount of sign information.

## A stationary price bound from just one sharp cut

On separate unpulsed copies measure the six probabilities p(f) for F₁ at launch. The weight outside the lowest line after the impulse and any number of complete sweeps is exactly

    ℓ = 1 − |Σ p(f) exp(iθf)|².

This gives .044458 on N and .058114 on P for either sign. For the stationary duration price F, let f₀ and f₁ be its two smallest values in the sector. Every cut-square sum is at most 172 and there are eight active exchanges per sweep, so F ≤ 4 × 172/108 + 8π/2 < 19. The measured cut and [calibrated lines](nine_meter.json) imply

    (f₁−f₀)ℓ ≤ Δ⟨F⟩ ≤ (19−f₀)ℓ.

Allow .00001 per cut probability, hence .00013 on ℓ, .0001 on f₀ and .001 on f₁. The stationary duration increases by **over .0157 on N and .0592 on P** even when W is negative. The final means are below 3.861 and 3.899 respectively, below the [independent division minima](../row_13/nine_split.md) 4.59582 and 4.91433 with the same held charge. Those minima use a disconnected apparatus. Neither comparison establishes a dissociation energy.

## What would decide physical transfer?

A separate calibrated work receiver could test whether it gains −W on these four trials after accounting for the pulse apparatus and any residual interaction. Compared with the negative pulse, the positive pulse would give the receiver over .0786 more on N and .1068 more on P. A receiver paid solely by the change of any fixed conserved price, including a common additive payment independent of pulse sign, predicts zero contrast. Repeat the zero-pulse trial and calibrate the two pulse settings separately for direct apparatus work. The predicted transfer is conditional. No such receiver is measured here. The ordered dynamics supply the active readings and the opposite signs, without giving an absolute rest energy or identifying a battery.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_15
.venv/bin/python -B -W error -m "$p.nine_cycle"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_nine_cycle"
~~~
