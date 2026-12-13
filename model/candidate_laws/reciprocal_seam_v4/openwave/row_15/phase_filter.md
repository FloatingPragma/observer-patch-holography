# Can the same reader isolate a rest phase?

**One fixed terminal comparison rejects the calculated split contribution at counts 48, 52 and 56 for all six launches. No such nonzero comparison covers four consecutive stops in this bank.** For a single prepared launch the opposite problem arises. The experimenter can select a fixed detector that reports any desired phase slope at all eight stops. A successful recovery alone cannot weigh the released ten.

[Sign probabilities](phase_filter.json) · [Derivation from the existing records](phase_filter.py) · [Checks](test_phase_filter.py) · [Single-stop recovery](../row_13/intact.md) · [Return spectrum](../row_13/spread.md)

**[Opening up the rest of the compact colour signals](../row_13/common.md)** removes the three-stop restriction. The wider detector can return the input and the stop together, even on the unmonitored release. It still allows arbitrary phases to be assigned at the eight calibrated stops. [A separate reference fixed from the launch](calibrated.md) tests the return without fitting those phases.

## What the holders compare

Use the [six signed launches](../row_13/escape.md#one-launch-and-one-release) on 1557806156 through 1557806862. Release `20261203-electric-seams-v1`, Level 202 radius 7,904, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac` supplies the path. This is a calculation from the [simulated follow-ups](../row_13/intact.json). Keep the companion mobile, the exterior fixed and faces parked. The stops are every four continuing counts from 48 through 76, one complete sweep apart, including waits. Use fresh launches.

At each stop keep the same 24 patterns with eight central charged readings at minimum price and the [three even colour signs](../row_13/intact.md#what-the-three-pairs-contribute). In this output basis Fₜ maps the six preparation amplitudes to the free terminal amplitudes. Gₜ gives the corresponding unnormalized amplitudes if a yes/no monitor at every count had never reported two adjacent vacancies separating neutral charged groups. Dₜ = Fₜ − Gₜ is the coherent sum of all first-split contributions, including later returns. These matrices can be compared against calibrated reference arms as in the [return experiment](../row_13/memory.md#compare-amplitudes-at-the-holders). Such control is supplied. The free arm has no intermediate measurement.

For a fixed linear terminal reader R require RDₜ = 0. This makes RFₜ and RGₜ identical. It cancels only the registered coherent sum. It places no veto on every separate history or on other fragmentation channels.

## Three stops work, four fail

Let B = [D₄₈ D₅₂ D₅₆]. For each of these three stops the rounded bank satisfies

    ‖By + Fₜx‖² ≥ 3.6 × 10⁻⁹ ‖x‖² + 4 × 10⁻¹¹ (‖x‖² + ‖y‖²).

Minimizing over y proves the claim for the projector Π perpendicular to the range of B. It rejects all three split contributions. Every normalized launch passes with probability above 3.6 × 10⁻⁹ per attempt. The six remaining output directions retain full rank at each of the three stops. They can encode the inputs differently at each stop.

For every four consecutive stops, the 24 columns of [Dₜ Dₜ₊₄ Dₜ₊₈ Dₜ₊₁₂] have smallest singular value above 10⁻⁵. They span the entire output space. Any fixed R annihilating them vanishes there. Indeed some stop must have ‖RDₜ‖ > 5 × 10⁻⁶ ‖R‖ for nonzero R, since the norm of the horizontal stack is at most twice the largest block norm. The [individual filters](../row_13/intact.md#a-terminal-test-on-the-uninterrupted-release) could change with the chosen stop.

## Can one accepted result identify the launch without the clock?

Suppose the receiver gets the terminal pattern and colour comparison, with the count withheld. Allow coherent access to all 24 alternatives. N and P name the neutral and positive **initial nines** with their respective compensators, each with three minority columns. Write Fₜᶜ for the three columns of class C. For each class and each pair of counts 48–52, 48–56 and 52–56, the square matrix

    [B  Fᵢᶜ  Fⱼᶜ]

has smallest singular value above .00002. Thus ΠFᵢᶜ and ΠFⱼᶜ span complementary three-dimensional spaces. Together the two ages of either class fill all six directions. Any fixed outcome after Π that is impossible on P at both ages must vanish on all six directions, including every N launch. The converse also holds. At one known stop the two classes instead occupy complementary spaces by the preceding six-column test. An outcome exclusive to one class then exists.

This also excludes simple persistence up to a scalar. No two nonzero same-class outputs at those different ages can be proportional, even allowing different minority superpositions. This holds after any fixed reader annihilating B that retains rank six on its orthogonal complement. A moving body or one whose internal profile changes could still be bound. The result concerns the complete accepted amplitudes, not each charge reading taken separately.

For a quantitative example draw the class, minority position and one of the three stops independently and uniformly. For any nonzero outcome that rejects B, the probability that the launch was N given that outcome is **above 20% and below 97%**. To see this put Hᶜ = Σₜ Fₜᶜ(Fₜᶜ)† over the three stops. A comparison row r† with r†B = 0 gives relative weights r†Hᴺr and r†Hᴾr. The integer check proves

    4Hᴺ − Hᴾ + 10000 BB† > 5 × 10⁻⁸ I,
    97Hᴾ − 3Hᴺ + 10000 BB† > 5 × 10⁻⁸ I.

The added term vanishes on this reader. Dividing by the sum of the two positive weights gives the bounds. Summing several rows preserves them. This concerns a single positive detection in the specified sector. Repeating a known preparation, reading the clock, or using the [two electric cuts on all trials](../row_14/class_charge.md) gives other information.

## A phase against a held output

Take x = N with minority A. Choose r = ΠF₄₈x normalized and keep this same output as the reference on all three trials. On that arm supply a repetition of the fourth matching alone. Keep all eleven cut prices and activate only contact 1557804864–1557804352. This hold is an apparatus assumption outside the free schedule. All 24 patterns have squared cut readings summing to 12 in thirds and even middle exchange, so the phase on r is exactly exp(−it/9) in the common convention. Assume a balanced coherent choice of arms with matched records and no surviving mark of the choice. The plus probabilities at calibrated relative phases 0 and π/2 are (1 + Re aₜ)/2 and (1 + Im aₜ)/2 with

    aₜ = exp(it/9) r† Fₜ x.

All unsuccessful overlaps contribute to the baseline. A common cost per stock cancels. The two relative prices −arg(aₜ₊₄/aₜ) are **−2.04771 and −1.68327 radians per sweep**, modulo whole turns. The three magnitudes exceed .00047. Absolute error 10⁻⁵ on each probability changes the difference of prices by at most 4 asin(2√2 × 10⁻⁵/.00047) < .25 radians. The difference exceeds .36. This tests a constant slope for this reader. Its calibration uses the three D blocks.

## How to produce an apparent line

Keep x fixed. Let Z contain the eight Fₜx columns followed by the eight Dₜx columns. The rounded record gives

    Z†Z > 8 (.00035)² diag(I₈,0₈) + 10⁻⁸ I₁₆.

For any eight phases φₜ choose a single reference r satisfying

    r† Fₜ x = .00035 exp(iφₜ − it/9),      r† Dₜ x = 0.

Indeed the requested row on Z has norm less than one as a functional on its range by Cauchy–Schwarz and the inequality. Extend to a unit vector using an orthogonal direction. This one held reference now produces the prescribed eight phases with the same projection probability .00035² per launch. The receipt gives the signs for zero and one radian per sweep. This control chooses the reader after seeing all eight complex responses. It predicts nothing about a new delay.

The integer check uses the real representation and positive leading minors at scale 10⁻¹¹ per amplitude component. Each stacked matrix has norm below .013. An operator error δ ≤ 10⁻⁹ costs at most (.026 + δ)δ in its Gram matrix, below the margins for rank and construction. For the probability bounds use δ ≤ 10⁻¹⁰ on each stack, so even 10100 times this Gram error is below 5 × 10⁻⁸. This preserves existence after recalibration. With a fixed unit reader the residual split amplitude can change by δ. No experimental precision or certified propagation error is assumed.

A different response outside this sector, or a rest line resolved by an independently chosen momentum and detector, remains possible. Neither an instantaneous minimum nor a programmable phase assigns a rest energy to a nine separately from its companion. The scoped [persistence proof](../row_04/SCOPE.md) is unchanged.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_15
.venv/bin/python -B -W error -m "$p.phase_filter" --mounted
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_phase_filter"
~~~

Omit `--mounted` for the deposited wiring. Verify `row_13/intact.json` first to check the underlying propagation.
