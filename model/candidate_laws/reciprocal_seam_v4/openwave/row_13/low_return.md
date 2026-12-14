# Test the whole low pair without a high launch

**Three relative phases and one binary comparison suffice.** At a selected return after 135 free sweeps both mobile guides pass. An extra sweep fails on both. A receiver could scramble the two low labels without ever leaving their span. This test resolves that change too.

**2a Observer measurements (effective quantum fields).** Observers compare the recovered signal with a fresh copy at a chosen stop. A return cannot establish continuous protection through the intervening visits. A crossing between holders gives no spacetime trajectory.

[Bounds and frequencies](low_return.json) · [Replay](low_return.py) · [Checks](test_low_return.py) · [Alternative local calibration](price_disturbance.md)

## What to compare

Use the same [mobile N and P lines](../row_14/mobile_charge.md), at any of the four offsets, on holders 1557806147 through 1557806862 with companion 1557806145 parked. Level 202 radius 7,904 wiring comes from release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. These are simulated follow-ups, with all nine exchanges, fixed exterior, parked faces and electric waits. Count four matching local records per sweep.

Choose z uniformly from the three cube roots of unity. Prepare (x₁ + z x₂)/√2 on the test guide. After the operation compare against a freshly prepared independent copy of that same launch at the same offset. Record the [whole-guide exchange sign](band_cost.md#can-an-outside-memory-know-whether-a-split-occurred), including the writes. Average the odd frequency p over the three settings. Supply the phase correspondence and the analyser. The device under test gets neither the chosen setting nor the comparison copy. Count every attempt.

| Intervention at the chosen offset | N odd | P odd |
|---|---:|---:|
| No operation | 0 | 0 |
| One free sweep | .006772 | .032025 |
| 135 free sweeps | .000749 | .000124 |
| 136 free sweeps | .011972 | .028281 |
| Copy the [split answer](split_mark.md) once and ignore it | > .226 | > .226 |

The [N](steady_floor.json) and [P](../row_14/mobile_charge.json) sweep phase differences Δ give p = (1−cos(nΔ))/4. The delay was chosen after inspecting these phases. A relative phase uncertainty 10⁻⁷ rad per sweep costs at most n × 10⁻⁷/4 in p. This allowance covers the two rounded phases and the [native residuals](steady_floor.md#counting-the-lines-and-numerical-scope) on the selected lines, including the [P checks](../row_14/mobile_charge.md#verification-of-the-finite-comparison). Allow another .0002 absolute on p including preparation, relative reference and detector. For the separate unread control let m be the mean diagonal of the two-line split effect and h its upper entry. For each setting the split probability r gives odd rate r(1−r), averaging to m(1−m)−|h|²/2. The [recorded effect](singlet_cuts.json) uncertainty .00002 changes that mean by at most .00002.

## Why one successful average protects every input

Allow any fixed trace-preserving quantum operation. Write its isometry J on the low pair, grouping all inaccessible outputs into vectors. Let

    J x₁ = x₁ a + x₂ c + u,      J x₂ = x₁ b + x₂ d + v

where u,v have guide outside Q = span(x₁,x₂). Each odd rate equals half of one minus the squared norm of (a+d+z b+conjugate(z)c)/2. Both z and z² average to zero, so

    8p = ‖a−d‖² + ‖b‖² + ‖c‖² + 2(‖u‖²+‖v‖²).

The leakage ℓ outside Q for any input is at most 4p. Subtract the common map x ↦ x ⊗ (a+d)/2. The sum of squared column norms of the remainder is at most 8p. Thus even with an external memory the probability of failing projection back onto the original joint pure input is at most 8p. Indeed the common map contributes nothing to failure, and the operator norm of the remainder cannot exceed its column bound. Purification gives trace distance at most √(8p) for mixed inputs too. The bounds persist with any subsequent common free evolution, transporting the references. They concern the completed intervention. An unmeasured intermediate departure and return remains possible.

With **p ≤ .001**, leakage is at most .004. At any later free stop the [vacancy gap](singlet_cuts.md) probability is below **.060** on either guide, and the three even tags with no split occur above **.295 N and .122 P**. For gap ceiling g and tag floor t on Q use (√(g(1−ℓ))+√((1−g)ℓ))² and (√(t(1−ℓ))−√ℓ)² respectively, by resolving the gap projection along Q and the tag amplitude by the triangle inequality. Conversely, sending even one input entirely to a vacancy-separated split requires p ≥ (1−g)/4 > .241.

On the full signed inventory a [conserved mean F](band_cost.md) with lowest two prices f₁,f₂ and [ceiling M](last_price.md#numerical-conditions) changes by at most

    (M−f₁) 4p + (f₂−f₁) √(8p) < .047 radians per sweep.

This follows by subtracting f₁ and bounding the change of the second population by trace distance. The price bound assumes the output stays in the [calibrated 12,600-dimensional colour-singlet sector](last_price.md#numerical-conditions) with the same composition and exterior. Stock counts alone do not establish that condition. For free sweeps alone F is exactly constant. Only a separately established conservation law for guide plus apparatus would equate the difference to an apparatus cost.

For a [stationary receiver conserving F+G](price_disturbance.md), one phase suffices. The vectors a,d, then b, then c lie in mutually distinct receiver price sectors after purifying a stationary input. The interference terms already vanish. Without that hypothesis swapping the two lines fools even both real settings ±1 while the three-phase average is .25.

## Motion and ordering after a small disturbance

Use independent trials of the calibrated intervention, without reading or conditioning on the exchange sign on these copies. Keep the same guide, exterior, signed inventory and free schedule. With p ≤ .001 the following two predictions hold for every low input.

**Motion.** At any subsequent visit C, take the [two records with fixed ends](whole_move.md#an-invariant-part-of-this-move). The fifth occupied seat crosses between 4 and 5, the same ordered three tags pass and all contiguous singlet divisions are rejected at both readings, with positive pairs at both ends. Counting either direction gives a probability per attempt above **.003293 N and .001073 P**. The protection through C applies to the specified subspace on that visit. It does not imply a rigid body or a sequence of successful crossings.

To see this, add the two disjoint starting-seat answers in [the four common probes](whole_move.json) before minimizing over inputs. For the summed probabilities a,b,x,y on the two lines and their normalized sums with phases 1 and i, the two-line effect has diagonals a,b and upper entry x−m+i(m−y), m=(a+b)/2. The replay checks both principal minors after subtracting **t = .0145 N or .0092 P** and twice the .00002 calibration allowance. Even the separate published floors summed without a common phase give .0116 and .007.

Purify the disturbed output as Y and normalize its projection onto Q (leaving the memory alone) to X. For the complete later event, including free transport and both readings, write A and r for its probabilities on X and Y. Then A ≥ t. Cauchy–Schwarz on success and failure gives

    √(1−ℓ) = |⟨X,Y⟩| ≤ √(Ar) + √((1−A)(1−r)).
    r ≥ max(0, √((1−ℓ)t) − √(ℓ(1−t)))².

The second line follows by writing the two square-root probability vectors as unit vectors in the first quadrant. Use ℓ ≤ .004. No projection onto Q is performed. The bounds concern the specified event before any further readout error.

**Price.** On separate copies before the motion test, use the conserved stationary mean F, omitting the parked link on both guides. The [full-sector calibration](rim_price.md#a-transfer-must-copy-the-entire-spacing) including .0004 per low price gives N below 3.069 on Q and P above 3.123 everywhere. Since Q reduces F and the [N ceiling](last_price.md#numerical-conditions) is 13.30, the post-intervention N mean is below .996 × 3.069 + .004 × 13.30 = **3.109924**. Thus P still exceeds N by more than **.013 radians per sweep**, even if only N passes the return test, provided both outputs stay in their respective calibrated sectors. Including the parked link adds 1/3 on P and zero on N. This statement concerns the stationary mean. A single sweep can differ, and the [held preparation reverses the ordering](../row_14/mobile_charge.md).

## If only the local charge apparatus is available

The same [local disagreement comparison](price_disturbance.md#what-the-three-trials-imply) works on the **actual approximate high preparation** w. Keep its exact conservation and stationary receiver hypotheses. Require low disagreements ≤ 10⁻⁵ on the true lines, and high disagreement ≤ 10⁻⁷ on w itself. Use the calibrated column errors ε = .0011 N, .000006 P relative to the exact high line. Select B for large shifts as before. Since B kills the exact high output, ‖BJw‖ ≤ ε. Centre the local question as H = R−I/2, of norm 1/2. Its mismatch is unchanged. Then

    |⟨x₂|H|w⟩| √p₂ ≤ ‖BJHw‖ ≤ √(10⁻⁷) + ε/2.

Here pᵢ is the large-shift rate on line i. For the left factor use the measured R overlap with w, subtract .000003 for the low column and ε/2 for the subtracted identity, since x₂ is orthogonal to the exact high line. This gives d > .00488 N and .00363 P.

To include small shifts enlarge B by just the nonzero small shifts allowed from x₁. None is allowed from x₂ by the [spacing check](rim_price.md#a-transfer-must-copy-the-entire-spacing). The earlier two-line comparison bounds the difference of the two square roots of selected rates by √(10⁻⁵)/c, with c = .071 N or .164 P. For x₂ alone its small rate is at most 10⁻⁵/c². Hence on either line, and by total-price orthogonality on every mixture or superposition,

    ℓ ≤ [(√(10⁻⁷)+ε/2)/d + √(10⁻⁵)/c]².

This is below **.050 N and .012 P** with existing column tolerances. These local limits are conditional calibration targets. The three-phase test above instead gives a positive numerical trial on ordinary free motion and needs no high launch, exact price conservation at the instrument, or local mismatch estimate. Neither comparison establishes mechanical breakup work or a rest mass.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_13
.venv/bin/python -B -m "$p.low_return"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_low_return" "$p.test_price_disturbance"
~~~
