# Does the pulse retime one contact?

**D1543 and D1544 can separate the exchange angle from the phase of the probe.** On the [signed compact pulse](mark_limit.md) the angle stays π/4. The phase changes by −.005128 radians in the wide comparison at unit load. This is a direct calibration against a particular matter clock. It does not assign proper seconds to a contact.

[Local sign means and results](mark_phase.json) · [Replay](mark_phase.py) · [Tests](test_mark_phase.py) · [Longer pilot](../row_27/probe_change.md)

## 2a · One write, two directions

Use fresh copies of the E,D launch, with the same exterior, zero internal field and equal charges for colours 1,2,3. These are simulated follow-ups. At N=960 the two D holders make the B contact ending at sweep 360, or write 720 counting waits. The wide primitive has width 1/80. Read shifted launches at their own centres, sweeps 330 and 390. A translation of the preparation and its stop preserves the local amplitudes since only sweep differences enter. At larger N centre the taps as in [the sign test](signed_marks.py).

* Just before B either holder applies the supplied local kick (I∓iG)/√2. G exchanges colours 1 and 3 and fixes 2. Leave the joint visit untouched.
* At either holder read X or Y on 1 and 3, keeping 2 as zero. Here X exchanges the two colours and Y takes 1 to i times 3 and 3 to −i times 1. Take Δ as the plus-labelled kick (minus i) minus the other, divided by two.
* For sender i and reader j form Tᵢⱼ=−ΔY+iΔX. Use four transfers on separate copies and form Q=−T₁₂T₂₁/(T₁₁T₂₂). Any nonzero complex gain per sender and per reader cancels, even if it varies with load. This requires the same settings and gains across the compared routes, calibrated quadratures and the specified kicks.

Let S interchange the two holders, U=exp[−iκ(I−S)]=aI+cS. Then a=exp(−iκ)cos κ, c=i exp(−iκ)sin κ. Take 0<κ<π/2. Let nᵢ be the probability of colour 2 at i, p the odd probability ⟨(I−S)/2⟩. The pair contains no 3 and at most one 2. With xᵢ the vector of amplitudes for 2 at i, including all spectators, put dᵢ=(nⱼ−⟨xᵢ,xⱼ⟩)/2 for j distinct from i. Thus d₁+d₂=p. Directly,

    Tᵢᵢ/a = 1−nᵢ−(1−exp(2iκ))dᵢ,
    Tᵢⱼ/c = 1−nᵢ−(1+exp(2iκ))dᵢ.

Indeed X+iY lowers 3 to twice 1. The odd kick difference isolates interference with the unperturbed arm because G²=I. Only a sender initially clear of 2 can emit 3. Once 3 is lowered at the terminal site, the retained and crossed arms respectively have the clear input and its swap. Their overlaps with the unperturbed arm use U† and U†S. This accounts for blocked senders without selection.

## Finite inversion

On a reflection-invariant pair nᵢ=n and dᵢ=p/2. With z=p/(2−2n−p),

    Q = tan²κ [(1−z exp(2iκ))/(1+z exp(2iκ))]².
    y = −|Im √Q|,                   tan²κ = (|Q|−y)/(1−y).

The root Z given by tan κ times the bracket has imaginary part y since z≥0. With t=tan κ the reality of (t−Z)(1−it)²/(t+Z) gives the inversion. The pure odd limit z→∞ gives the same Q as blank. In particular |Q|=1 exactly at π/4. The modulus of the squared bracket reinforces the departure of tan²κ from one, so 4|κ−π/4|≤|log |Q||. Relative complex errors ≤ε<1 per transfer add at most 4 atanh ε to the right side, and at most 4 asin ε to the phase error modulo a turn.

For z<1 take Re Z>0. Then z=|(t−Z)/(t+Z)|. On D the initial difference of even-cell profiles is odd about the central B pair. Both matchings commute with this reflection inside the padded paths. Hence x₁=−x₂ here, p=2n and **p=2z/(1+2z)**. The measured probability of any occupied D site is only .12654 on the wide unit trial, ensuring the low-load branch. The measured Q has modulus one and phase −.00512760. This yields p=.00255724, checkable by 1−2 Pr(equal) in the four common unbiased bases on unprobed copies. Relative transfer errors below .00064 separate this ideal phase from zero even allowing that error on a blank. No such counting precision is assumed.

## Local action and the clock control

At blank vary the signed load ξ. Allow a simultaneous differentiable change κ(ξ) from π/4. The two orientation formulas give, without reflection symmetry,

    (log Q)′ = 4κ′ − 2i p′.

Thus the phase slope independently gives the odd rate slope and hence the slope of the fixed exchange generator (π/2)p. Summing over B on E and D gives the [previously bounded contact price](mark_dark.md#why-2n-jₙ-tends-to-the-independently-measured-m),

    −N Σ Im(log Q)′ = 2N Σp′ = M_N + O(1/N).

The B rates agree immediately before and after B. With the registered fixed angle and stable transfer gains, the exact derivative of each T divided by its blank value is (T(1)/T(0)−1)/c₀, where c₀ is the separately measured probability of the blank at unit load. Tracing out the other path removes blank-to-occupied interference and the remaining occupied term scales as ξ/[1+ξ(1/c₀−1)]. This finite shortcut requires fixed turns. To test changing turns use Q at varied loads or the exact mirror inversion. For an angular menu with load ξ times each channel weight, sum the log slopes across independently probed channels. A single vanishing-weight channel loses sensitivity.

| Width | N | Phase estimate of M_N | Independent signs |
|---|---:|---:|---:|
| 1/80 | 960 | 26.6183 | 27.6244 |
| 1/80 | 10240 | 28.2316 | 28.3972 |
| 1/160 | 10240 | 56.1206 | 56.7519 |

The raw price at each translated centre is unchanged. Multiplying by the calibrated centre label gives the static energy comparison for these symmetric pulse profiles. At N=960 the earlier and later wide estimates are 12.4773 and 14.1410, versus 12.9489 and 14.6755 from signs. Both ratios are 17/15. The labels are necessary.

**2b · What the comparison rules out.** A change of duration alone acting on a blank through this generator always gives real positive Q. Conversely a changed law multiplying just the joint 2,3 stock by i adds a real 2p′ in place of −2i p′ and can fake retiming while passing every blank. The [tests](test_mark_phase.py) check the actual sector turns, added phase and a simultaneous exposure drift. The v4 result measures exchange angle per continuing visit. A proper-time interpretation still needs an independently stable rate per proper tick. Clock and generator drifts that preserve their product remain indistinguishable. No spatial response or gravitational strength follows.

Run `.venv/bin/python -B -W error -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.mark_phase` from the repository root.
