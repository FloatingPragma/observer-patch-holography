# A positive split can beat seven after selection

A supplied coherent controller and exchange detector attain **7.01159099 to 7.01159248** on the [positive split at 2,108 intervening comparisons](../README.md). The split occurs on **4.5126% of heralded trials**, or 0.04178% with the preparation herald included. Keeping every heralded attempt in the denominator, its contribution is **at most 0.316405**.

Observers can therefore find an isolated site and still rule out [independent fragments](../../../../uniform_source/README.md#why-independent-fragments-cannot-score-above-seven) on this selected sample. They cannot infer attachment from that score alone. The [all-attempt bound](../../README.md) still holds. The conditional upper bound of 7.24 on this class of positive splits is also below the [monitored recoil scores](../../../../../row_14/independent_mass/README.md) on their separate preparation. This calculation establishes neither spontaneous escape nor binding nor free recoil.

[Plan](DESIGN.md) · [Two bookings](../receipt.json) · [Analyzer settings](loops.json) · [Calculation](score.py) · [Exact receipt](receipt.json) · [Tests](test_score.py)

## Prepare all paths in one comparison

Use the [positive release](../../../../uniform_release/README.md) at (6,20,7), (10,11,36), (37,39,78), with exterior probe 9. The [source](../../../../uniform_source/README.md) uses cyclic port one and all three alternating heralds. Given the prepared tips and services the selected probe and heralds have probability 1/108. In each collar block the holders' signed outward sums have 81 equiprobable assignments j with 48 equally likely colour outcomes apiece. Calibrate on separate copies. Keep those labels unread during the comparison.

The [priced paths](../witness.py) give one launch j(i) and two sets of disjoint exchanges for each of 63 distinct terminal assignments i. Every path satisfies the same peak field work allowance of 0.000001 above its own sharp launch at both bookings. The common delay counts 2,108 additional records per participating observer under [c3 and c6](../../../../../../SPEC.md#declared-construction). Use the same delay on idle copies. The delivered groups are (6,7,20), (10,11,36), (37,39,79). Site 79 is isolated among the nine. The probe remains at 9.

Take A to be the adjacency on the 63 assignments for exchanging one weak and one colour within a triple or two opposite weak labels. Set

    v = (I+A)¹⁰ 1
    M = max_j Σ_{i with j(i)=j} vᵢ² = 19695817725085367496.

The controller deliberately favours assignments with many eligible partners. Equal amplitudes would give at most 432/63. For each input j coherently rotate a blank route register into the vector with entries vᵢ/√M for its listed routes and the remaining nonnegative amplitude on idle. Its squared norm is one by construction, so a controlled reflection suffices. Uncompute the input scratch before moving. Fifteen inputs have routes and the other 66 remain idle with certainty. Execute the two bookings controlled by that register. An exclusive-or of the route code computed from the final material word clears the register, since every split assignment specifies its unique route and the connected idle words specify zero. Distinct launches have disjoint output support including their idle alternatives. This gives an isometry with

    P(split | herald) = Σᵢ vᵢ² / (81 M).

Record the placement and probe without resolving charges. Conditional on that split the magnitude for each resolved colour word is vᵢ/√(48 Σ v²). The [route check](arms.py) tracks all occupied positions. For each of 432 directed assignment comparisons the transposition carries the 48 actual colour words bijectively to the partner's 48. No source paths merge into one resolved word.

## What the detector reads

Compare idle and a transposition on fresh copies at relative pointer angles 0 and π/2. In each final material word the two plus-minus probability differences give the two quadratures of the product of the incident amplitudes times the arm overlap. Take the length **before** summing across words, resolving collars separately. Colour signs, source phases and scalar phases from the bookings can be arbitrary provided they repeat across the two angles. An uncontrolled record that distinguishes the arms can destroy the overlap.

For the [unit-weight reader](../../../../contrast_floor/README.md), summing the 48 lengths per assignment gives

    S = Σ_{i→h} vᵢ vₕ |overlapᵢₕ| / Σᵢ vᵢ².

The active comparison below is a transposition followed by a unitary field translation controlled by the resulting material word. Each final word has a unique predecessor for that transposition. This preserves the Cauchy bound used in the independent-fragment test. Use zero correction on pairs without two supported partners. Their contribution vanishes.

## Erasing field distinctions at the detector

Here are the audit coordinates for precomputing the settings. No detector reads the microscopic field to decide its next move. In electric thirds let U be the free field step, gⱼ the launch gradient, rⱼ the launch residual with norm at most R = 1677914341/10¹², uᵢ and wᵢ the two signed current pulses, and Tᵢ the tree current with the final outward sums on the ordered breadth-first tree rooted at 13. Immediately after the second booking the displacement is

    (Tᵢ,0) + tᵢ + U²¹⁰⁸ rⱼ
    tᵢ = (gⱼ,0) + U²¹⁰⁸(uᵢ,0) + (wᵢ − Tᵢ,0).

The first line has the final divergence, so tᵢ is transverse. For i→h the active tree transposition writes exactly Tₕ−Tᵢ and restores all intermediate stocks. For each assignment the fixed integer table supplies eleven face columns Fᵢ,ₛ, with the last face zero. Write C for the oriented face boundaries and define

    Lᵢ = Σ_{s=0}¹⁰ U^(10−s) (C Fᵢ,ₛ, 0).

At each appointment s write the h circulation and the reverse i circulation on the active arm. Run ten forward field steps on both arms. A coherent control computed from the transposed word h and the chosen pair determines both lists and is cleared after use. At each appointment bring the first +1 stock in the output order to 6 by a tree transposition. Use the [closed exchange compiler](../../../../gradient_release/CYCLES.md) with vacancy 1 and undo the placement before the next field step. The two placement currents cancel. The replay checks the compiler on formal stock identities. Each eligible active branch costs **108,801 to 138,843 whole exchanges** including the comparison transposition.

The peak allowance covers the two delivery bookings and intervening field steps only. The coherent controls on unread labels, matched appointments, charge reference and terminal apparatus are supplied. No limit on detector work or controller energy is proved. Intermediate bookings within each detector appointment have no intervening field step. Reversing a circulation reverses bookings within one appointment only.

## Exact margins and controls

For face lengths k the update is B′ = B − 2(CᵀE)/k, E′ = E + CB′/3. Its conserved norm squared is

    Q = EᵀE + Bᵀ diag(k/6) B − EᵀCB/3.

Compute Lᵢ − U¹⁰ tᵢ on a 10⁻¹¹ grid. Rounding the launch gradient costs at most 11 grid units in norm. Each update rounds every magnetic component by less than one grid unit, costing at most √40 in magnetic norm and 2√105/3 in subsequent electric drift. Rounding the electric update adds at most √105. The triangle inequality gives fewer than 30 grid units per step. The reader evaluates 6Q with arbitrary-size integers and adds 30 × 2,118 + 11 grid units after an upward integer square root. The largest certified error ε is 0.00027053526. Thus the final active i and idle h displacements differ by at most 2(ε+R) < 0.004.

The [mode check](../../../../contrast_floor/measure.py) gives 1 ≤ ω ≤ 3. In the [common displaced vacuum](../../../../persistent_comparison/README.md) at κ = 18 the overlap modulus is exp(−Σ Qₘ/(72ωₘ)). Its lower bound is 1 − [2(ε+R)]²/72. Multiplying the [integer quotient](../README.md) by this factor gives the stated interval's lower endpoint. The upper endpoint uses unit visibility. The probabilities here are predictions for ideal repeatable comparisons. No finite-sample precision is assumed.

| Intervention on the same selected sample | Score at most |
| --- | ---: |
| Retain an orthogonal route record | 0 |
| Retain only the input assignment j | 2.009416 |
| Omit the eleven correction blocks | 6.575167 |

The input record restricts the sum to equal j. With no corrections, bound each separation below by the positive part of ‖tᵢ−tₕ‖ less twice the launch radius and both propagation errors. If this lower bound is d, visibility is at most 1/(1+d²/216). The tests also perturb a single loop, reverse a correction sign and check the two-angle reconstruction with varying phases.

## Numerical cross-check on the signed launch

The [independent calculation](crosscheck.py) uses the same declared inputs and proposed routes. It starts from the Collider columns for all 3,888 signed source words and follows the occupied labels through both moves. It calculates the field overlaps by normal modes for 20,736 directed comparisons resolved by colour. The score is 7.01159243. Retaining the input label gives 2.00941520. Omitting the detector correction gives 6.36493624. Reversing its sign gives 5.11754503. The correction on the active arm from i to h is the programme for h **minus** the programme for i.

These numbers check the predicted two-angle readings numerically. The proof uses the bounds above. The preparation, repeated phase convention, coherent erasure and programmed readout are supplied. A passive split of a freely evolving group is a different experiment.

## Replay

From the reverse-engineering-reality root use the [parent environment](../../README.md#replay) and the sibling Collider checkout. The first two commands verify the earlier work prices. The third compares the full receipt. The fourth tests the isometry and quadratures and checks a pair's ten detector steps from the rounded inputs using exact fractions in the Collider. The fifth checks all signed comparisons numerically.

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_13.coherent_exit.overlap.common
python3 -B -m "$m.replay"
python3 -B -m unittest "$m.test_common"
python3 -B -m "$m.attainable.score"
python3 -B -m unittest "$m.attainable.test_score"
python3 -B -m "$m.attainable.crosscheck"
~~~

[Optional search](propose.py) used lattice reduction with fpylll to propose integer tables. The proof needs only the saved integers. This is a commissioned comparison on release `20261203-electric-seams-v1`, Level 1 seed 2026120113, with manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. No archived Level 202 trajectory is used.
