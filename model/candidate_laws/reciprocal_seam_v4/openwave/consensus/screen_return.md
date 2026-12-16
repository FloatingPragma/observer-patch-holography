# A continuum two-point function from sharp local records

**One localized mark, a reference holder and a spare recover the same ordered two-point function as the earlier coherent colour probes.** The preparation uses one inventory throughout. Every detector asks a yes/no question about presence. The angular settings and their physical interpretation remain separate.

[Records](screen_return.json) · [Replay](screen_return.py) · [Native checks](test_screen_return.py) · [Proof for arbitrary return](ScreenReturn.lean) · [Directional test](cone_return.md)

## 1 → 2a · Four binary comparisons

Use a supplied open path of 4H+8 holders, the same two alternating matchings and the same central four taps starting at 2H+2 as in [the current calculation](../row_28/guide_current.md). With H=770 these are 1542 through 1545. For each input i add a side link from i to a reference r and a second from r to a spare s. The extended path is a tree with maximum degree three. Use the registered [exchange generator](../../dynamics.py) with controlled appointments. This is a simulated follow-up on a supplied apparatus. Its 3,088 path sites and two side sites are not claimed to occur in an archived history.

Use vacancies with a single neutral 4. As a second implementation use 1 as background and 2 as the mark, with the compensating exterior. In this colour implementation carry one third outward on each of i→r and r→s, with zero field on the main path. The degree-three input then has zero exterior, r has one third and s two thirds. All words pay the same phase. The neutral implementation needs no such flux. On either alphabet the mark stays within its one-mark sector and the local exchange is the [same gate as the two-wing experiment](wing_records.md).

Write a=(1−i)/2 and b=(1+i)/2, with i in these constants denoting the imaginary unit. Each turn has amplitude a for staying and b for crossing. Two turns on the same link swap the contents exactly, up to a common phase.

1. Start with the mark sharply at the chosen input. Turn once between this tap and r. Keep r and s idle while the path evolves n sweeps. Each sweep costs two continuing local writes, including waits. Every location outside the selected finite cone starts in the background.
2. Route the queried output j back to the input by adjacent full swaps. This takes 2|i−j| additional writes. For the four taps it costs at most six. The preparation and the route are excluded from the delay n. Use matched release and stop events and retain failed attempts.
3. On separate copies read presence at r (rate z) or the input (rate w) immediately after routing. Alternatively turn once on r and the input before asking r (rate y), or first turn s and r, then r and the input before asking r (rate m). Pad the shorter terminal settings with waits. Only the local presence question changes.

Let U be the amplitude from input to output under the two matchings, relative to the blank. The routed amplitudes on s,r,input are 0,b,aU. Amplitude outside this triple contributes ordinary misses. Hence

    z=|b|²,   w=|aU|²,   y=|ab+baU|²,   m=|a²b+baU|²,
    U = (2y−w−z) + i(w+2y−4m).

[Lean](ScreenReturn.lean) proves the identity for every complex U and a maximum amplitude error √53 ε per entry for absolute errors ε in each probability. This does not require a fitted complex amplitude or a superposition of different total populations. It does require coherent exchange, a parked reference and the stated routing. Conjugating every phase, including the analyzer, preserves all these probabilities. The orientation of the imaginary part uses the declared gate convention.

A [rank test](return_memory.md) quantifies the memory required by exact and approximate readers. A [fourth comparison](paired_moment.md) tests what happens when the same preparation receives another question.

## Which part of the signal carries the order?

Measure immediately after splitting whether r has the mark, pool both answers and repeat the experiment. Both z and w are unchanged at every lag. Now y=(z+w)/2 and m=z/4+w/2. The reconstructed complex amplitude vanishes. Separate position histories therefore cannot substitute for the final interference questions. The full generator checks every start and end pair on both alphabets, with and without this mark, through four sweeps.

## From these readings to the field

On each of the sixteen tap pairs apply the identity. Only after reading the rates use the real weights E=(1,1,0,0)/√2 and D=(1,1,−1,−1)/2. Form

    Aₙ = Eᵀ Uₙ E,    Bₙ = Dᵀ Uₙ D,    Wₙ = Aₙ Bₙ,    W₋ₙ = conjugate(Wₙ).

Use independent copies for the two factors. All **49,344** settings through n=770 reproduce the previous ordered comparison. The largest discrepancy across 771 products is below 10⁻¹² against both the original terminal-sign simulation and the closed formula. The [receipt](screen_return.json) retains representative full tables. The replay checks every stop. With a local error ε the product error is at most 6δ+8δ² where δ=√53 ε, by the two squared ℓ¹ norms 2 and 4 and |Aₙ|,|Bₙ|≤1. These are computed rates, with no shot precision assumed.

The identity is independent of path length. Finite propagation keeps an end outside the readout cone for every n≤H. Thus the [analytic coefficient calculation](../row_28/guide_current.md#what-fixes-the-return-without-a-fit) applies at each length. In particular W₀=1, W₁=−1/4−i/2 and every later positive lag is real. Its contact and tail give the same distributional limit for smooth compactly supported tests f,

    πN Σₙ Wₙ f(n/N) → ⟨−(t−i0)⁻², f⟩.

Increase H to cover the test support in sweeps. For noisy data a sufficient worst-case condition is ε=o(N⁻²), since O(N) terms are multiplied by N. A single finite history gives no such guarantee.

With the specified delays Δt−ν·Δx and normalized directions converging to the uniform sphere, the [angular integral](../row_28/current_field.md#the-resulting-field-and-its-action) then gives the free massless scalar covariance

    1 / {4π² [|Δx|²−(Δt−i0)²]}.

This is equality of the ordered **two-point** reading for a family of preparations. Test functions, direction labels and unit conversion remain supplied. Inferring every higher moment requires the extra independent-copy and operator hypotheses of that construction. A product of means from fresh launches alone cannot prove Gaussian statistics, an interacting field, a de Sitter clock or gravity. A finite check of angular consistency is [available here](cone_return.md).

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.consensus
.venv/bin/python -B -W error -m "$p.screen_return"
.venv/bin/python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$p.test_screen_return"
~~~
