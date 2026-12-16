# A moving visitor can reproduce the area ratio at fixed distances

**The observed shift ratio is 1.894427 on a pair with identical local exchange, current and pressure.** It recovers a colour distance from a shift in arrival rates. A single intervening question removes the shift. This is a control for the [proposed test of a moving source](layer_aperture.md), which predicts that same number on a different pair of preparations.

[Simulation](colour_range.py) · [Signs and squares](colour_range.json) · [Full evolution](test_colour_range.py) · [Conditional proofs](RangeShift.lean) · [Shorter instrument](one_setting.md)

## 2a · One extra question

Use the [seven named observers, preparation and local clocks](charge_profile.md) at 1235 on Level 202 r13952, shot 0, seed 2026120202, release `20261203-electric-seams-v1`, manifest SHA-256 `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`. X here is 1370899760 beside 3. Only the arm 34 and 45 comparisons use the same three holders as the [separate spoke trial](../row_27/spoke_trial.md). Repeated preparations and analysers are supplied.

Prepare the complement pair I/20 ± U/40. On neutral copies every proper marginal agrees at all appointments and the full spectra agree. On the copies with the visitor the position frequencies agree through write 6. At 7, probability δ = .00061020691 moves from 5 to 4 in the plus-minus difference. The [interval check](test_charge_profile.py) resolves its sign. The other five positions have zero difference by the support argument there.

Repeat, changing one thing. At write 6 ask holder 5 whether the colour arrived and pool both outcomes. This removes the interference between the two inputs to 45. For either preparation,

    p₅(7) = P p₄(6) + (1−P) p₅(6),
    P = (g sin w / w)²,   g = π/4,   w² = g² + (1/216)².

This follows from the [exchange probability](../../SPEC.md#the-local-comparison) on the zero-field launch, since a charge at 4 or 5 determines the price difference independently of the neutral letters. The test verifies the equality as an operator on all twenty launch columns. The question has no effect on the other disjoint detectors. All position contrasts now vanish. Count the intervention separately from continuing release writes and keep all trials.

## 2a · A comparison without position in the estimator

Use fresh visitor copies. Pick one reference a, holder 3 or 4. Prepare a colour in the positive ray of a uniform port m. Each possible receiver checks for the colour after the last free contact. The receiver that has it applies its local rotation, then compares the positive m and opposite rays. Count +1 or −1, replacing a zero report by a fair sign. Pool the sign across receivers. The position itself never enters the ratio.

Supply aligned charts, an addressable terminal analyser and the [booked control and reference](../../GAUGE.md) with compensation restored. The free evolution has no intermediate pulses. All signed angles use multiples of π/6. Pulse records and their clock costs are separate from the free writes. Do not expose an unfiltered neutral spectator to a partial word.

* Orient 12,23,34,45,56,3X forward. Their source ports are 1,8,1,0,1,3. On each use opposite signed pulses at p and its antipode to make a colour rotation Rₚ(θ). Use a second common axis q picked uniformly over the six antipodal pairs. Equal π pulses at q and its antipode give the half-turn D on colour and −I on the weak block.
* Set W = Rₚ D Rₚ⁻¹ D⁻¹. Its completed weak block is I. Use the inverse **whole word** on the way back. Starting with G₁=I, set Gⱼ=WᵢⱼGᵢ down the tree. Receiver j applies GⱼGₐ⁻¹. The [one-angle alternative](one_setting.md) orients both arms outward from odd sites. It has the same second derivative after averaging. Its finite-angle means can differ.
* For a real colour rotation T the sign averaged over m is tr(T)/3, checked with the twelve actual projectors. For each endpoint define the squared range as −9/16 times the second derivative of this mean at θ=0 averaged over q. The tangent to each word has axis (I−D)vₚ, with vₚ the unit port axis. Tangents add along the path. For a sum v the second derivative is −2‖(I−D)v‖²/3. Averaging the squared norm gives 8‖v‖²/3 since the mean axis projector is I/3. This recovers the ordinary squared norm of the sum in the adopted colour calibration.
* The longest path from either centre uses three edges. Each word has angular degree at most two. For θⱼ=jπ/6, j=0,…,11, differentiate the pooled mean using weights −73/6 at zero and (−1)ʲ⁺¹/(2 sin²(θⱼ/2)) elsewhere. The test checks every mode through six. This works even for the sixth sine, whose second derivative vanishes at zero.

**Why a fixed calibration survives any motion here.** Imagine preparing GₓGₐ⁻¹ and conjugating each contact by the receiver word, first its inverse and then the word. A stay cancels. A transfer i→j carries GⱼGᵢ⁻¹. Every path to k ends with GₖGₐ⁻¹, including all backtracks. The [full replay](test_colour_range.py) checks this while propagating all three colours and all 140 position and spectator words. A wrong return rotation fails. Thus placing the rotations entirely at reception gives the same answer. This statement assumes a single visitor with colour-independent propagation on the tree and fixed rotations. It does not require stationary neutral letters.

## 2b · Which distance did the observers recover?

Write Mₐ for the pooled squared range and s for the 35 square. Nearest neighbours have unit length. At write 7 only the assignments to 4 and 5 enter the difference. The [finite proof](RangeShift.lean) gives

    ΔM₃ = δ(1−s),    ΔM₄ = −δ,    s = 1 + ΔM₃/ΔM₄.

The two differences are −.001155993 and −.000610207. Their ratio gives s = 2.894427. It agrees with the [independent colour sign calibration](../row_27/spoke_projection.md) and separates it from the stopped field square 3. The [monitored return range](../row_27/visit_range.md) would instead give square 4 in unit links. The three measurements address different operational distances.

**Resolution.** Draw j with probability proportional to the absolute weight and reverse the reported sign for positive weights. Multiply its mean by 20.25. The receipt simulates eight independent binomial samples of 2⁴⁸ signs for the two references, two preparations and two monitoring choices. A simultaneous Hoeffding allowance of .000005312 per mean includes rounding probabilities to eleven decimals and has failure probability below .001. Taking the extreme ratios gives [2.84498,2.94592]. These are synthetic sampling targets. The monitored denominator is unresolved and the ratio then has no meaning.

**Check the relative gains.** Fixed visibilities λ₄,λ₅ would give δ(λ₄−sλ₅) and −δλ₅. Even the correct colour calibration would return 3 if λ₄/λ₅ = 2/√5. Take an idle sign on separate copies with the same gains. Its contrast B is δ(λ₄−λ₅). Then 1+(ΔM₃−B)/ΔM₄ recovers s when the denominator is resolved. Add the uncertainty of B to the numerator budget. The simulation above uses unit visibility.

**What this excludes.** At write 6 the F and R changes in M₃ are −.00221710 and +.00070234. At 4 as centre they are −.00485331 and +.00148123. Both profiles add the same positive total. Neither centre passes the [nonnegative weighting test](profile_area.md) in either orientation. V₀ changes both means with zero profile. The colour response conditional on each endpoint stays fixed by construction. A convincing geometric response must distinguish a change of the calibration itself from changed arrival frequencies. Physical area at fixed proper volume, light propagation and the gravitational strength still require independent premises.
