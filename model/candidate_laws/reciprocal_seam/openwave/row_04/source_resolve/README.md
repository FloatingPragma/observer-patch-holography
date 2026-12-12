# Which of three equal packet sources fired?

**[Can observers locate the launch without knowing the balancing charges?](../blind_origin/README.md)** Repeat the same hidden launch. Observers 52 and 56 learn its direction from accompanying radiation. Three more readings at the edge of the source region locate the contact across 456,456 possible preparations. No exchange is needed after release. Every pair of extra contacts still has a tie. Even all contacts with both ends outside the region leave 225 ties. The packet count alone cannot give the direction.

At the [catalogue contact 52–56](https://ldc.floatingpragma.ai/catalogue.html#memory), radiation counts leave contacts 0–4, 0–3 and 1–3 tied. With three fixed compensators, the same contact can distinguish **all six ordered launches**. It uses a separate reading of the charge background. Unknown compensators admit an exact collision.

[Design](DESIGN.md) · [Predictions and pulse weights](result.json) · [Replay](resolve.py) · [Independent tests](test_resolve.py)

## Records to compare

These are calculated follow-ups on the 80-owner Level 1 chart, seed 2026120113, release `20261203-electric-seams-v1`, manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. Contact 1–3 was strict in that archive. Alternative launches, new compensators and detector readings are simulated.

* Source owners x,y privately log their ordered contact. Put a double at x, vacancy at y, one colour each at 12,19,45 and upper singles elsewhere. These fixed compensators replace source-dependent spectator choices. Calibrate divergence to charge and use the stationary gradient and radiation vacuum. Perform the [equal visit](../equal_visit/PROOF.md) with one physical exchange. Announce the flag and record count, keeping the address hidden until the comparison. Only nonblank stays enter the packet banks. Every failure costs an attempt.
* After the stay, x holds lower (−3), y upper (0). All stocks are single. Under [c1–c6](../../../SPEC.md#declared-construction), continue freely for 0, 1, 13, 150, 151 or 1,024 owner comparisons. Owners 52 and 56 run one of the [two local sign banks](../local_flight/README.md) through another 1,019 comparisons. Added pulses below eliminate prior knowledge of the steady background without extending the window.
* After recording that sign, use two binary probes to identify x. The source, following a common prebooked schedule, exchanges the two stocks once. Use a third probe to identify y. Each probe spans 104 comparisons between its first and last coupling. Use separate windows with ordinary free comparisons for readout between them. The terminal exchange sends a real signal after both free flight and packet detection. Keep every sign regardless of the later label. Compare labels with the source log.

The oriented face rows along 4→0→3→1 agree. Reversal negates both coherent displacements. The steady gradient contributes equal phases as each history visits the shifted branch for one interval. All six have stay probability **0.0006777797 per attempt**, the same one-quantum projector and the same packet sign means. The lower bound for **one quantum in that packet and none elsewhere** is **0.96451** after the extra tolerance below. At thirteen records withholding the wait gives an upper bound below **0.193**. Counts refer to ensembles of stays. Only the source label is resolved on an individual launch.

## A local comparison that removes all radiation

On each fixed-charge interval the raw electric reading is

    E(t) = G + Σ sₖ Rₖᵗ bₖ + conjugate terms,
    G = pᵀ q,    D Dᵀ p = D[:,52–56].

Here q is the vector of charges, D oriented divergence, and p grounded at holder 0. The steady gradient is Dᵀ(DDᵀ)⁺q. The 26 rotating lines exhaust the remaining electric directions by the [oscillator proof](../quantum_flight/PROOF.md) and chart rank. A transfer changes G and launches a compensating transient. The remote listener needs the full window.

Write L = A⁻¹CᵀC for face areas A and circulation C, T = I − L/18. The free rotation Rₖ has cosine equal to the corresponding eigenvalue of T. Form

    F(x) = det(xI − (4T² − 2I)) / (x−2),
    P(z) = z²⁶ F(z + 1/z).

Removing the constant face leaves degree 26 in F. P has all Rₖ² and conjugates as roots. Exact rational computation gives 53 strictly positive coefficients. Divide by their sum to get λⱼ. At every start n,

    Σⱼ λⱼ E(n + 2j) = G.

This operator identity applies to arbitrary radiation. Positivity minimizes the absolute weight sum at one. Among even-offset windows no shorter span suffices. The [single-contact rank proof](../local_flight/README.md#why-one-seam-suffices) gives every line nonzero and distinct, with angles in (0, π/3]. Squaring leaves 52 distinct roots including conjugates.

Use a +X pointer with couplings exp(−i g λⱼ E Z/2) and an opposite phase for offset H. The final X mean is cos(g(G−H)). The electric commutators are scalars and Z² = I, so ordering adds a common phase. Ideal cancellation leaves all radiation unchanged. Different charge sectors can dephase. Launch choices are classical.

For each packet sign with pulse weights w, add −(Σw)λⱼ at even offsets, combining coincident controls on that pointer. This subtracts just the steady term without a source label. Original local vacuum and sharp-history calibrations still apply. Reversing the launch negates the two-plane basis, preserving its sampling law.

## Read the address

Gₓ = p₁₂ + p₁₉ + p₄₅ − 3pₓ. Exact elimination shows distinct values for **all 76 holders on nonbridge contacts**, closest difference 0.00010216 between 17 and 69. Only four enter the decoder.

| Rung | Holder | Steady reading |
| ---: | ---: | ---: |
| 0 | 4 | −0.03933 |
| 1 | 0 | −0.03266 |
| 2 | 3 | −0.02598 |
| 3 | 1 | −0.01930 |

The step Δ = 4370461048097857/654598865813391061 follows from harmonicity at 0 and 3. The side branch off 0 carries zero test current. Calibrate H₀ = G₄ and Δ = G₀−G₄ on independent sharp copies by averaging raw stationary readings. The other two are held predictions. Offset, gain and timing accuracy are assumptions.

Score −X as bit 1. Take (g,H) = (π/Δ,H₀), then (π/(2Δ),H₀ + b₀Δ). Bit b₀ reports parity, b₁ distinguishes rungs of that parity. After the exchange the new rung has opposite parity. Take (π/(2Δ),H₀ + (1−b₀)Δ) for b₂. Decode the two rungs as b₀ + 2b₁ and 1−b₀ + 2b₂. Only the first measured bit enters later settings. Three binary outputs are necessary for six deterministic labels on this menu. Without transfer the first two bits leave two possible neighbours at either interior origin. Shifting the zero one rung flips every parity.

For a repeated unknown ordered contact, instead read two bits separately on nonblank stay and moved trials. [The same preparation](../equal_visit/PROOF.md) gives equal rates. The moved branch retains its write and places −3 at y. Its radiation cancels in the label reading. This identifies the repeated preparation without a terminal transfer.

## Resolution and controls

Keep the [earlier error budget](../local_flight/README.md#resolution-and-scope), including 10⁻¹² absolute accuracy of calibrated matrix entries, mean occupation at most two and radial cap 40. For the added packet pulses take unit-sum weights with absolute errors summing to at most 10⁻¹⁰. The multiplier is bounded by √52 √40 / 0.047 from the calibrated singular value. The listener vacuum deviation is below 2.57, so the extra Weyl argument has norm at most δ = 2.57·10⁻¹⁰ √52 √40 / 0.047. The sign changes by at most δ(√10 + √40 + 0.001) < 0.000003, allowing the original frame error. The two bank coefficients sum to less than 53 in absolute value. This lowers 0.9646692975 to at least 0.9645102965 including rounding.

For the label probes allow unit-sum weights with absolute errors summing to 10⁻⁶ per probe. Keep gains and offsets exact. On mean occupation N a quadrature of coefficient norm d acts with vector norm at most d(√N + √(N+1)) ≤ d√(4N+2). On ideal label histories N ≤ 25 suffices. Starting from at most two, the packet pointer adds displacement at most (√40 + 0.001)/2 per Z branch and the terminal exchange less than 0.3. The sum with √2 is below five. This averages over both packet signs.

Up to common phases each imperfect label interaction changes the vector by at most |g|·2.57·10⁻⁶√102/2 on the ideal input. Sum by telescoping with earlier bits in orthogonal registers. Only ideal branches enter each local estimate. The sum of gains is 2π/Δ. Projecting onto wrong bits gives error probability at most the squared sum, **0.000149164**. This is a sensitivity calculation.

Changing the guards defeats even exact pulses. Launch 1→3 with colours at 18,25,40 and launch 3→0 with colours at 1,16,40 give identical steady readings before and after exchange and identical oriented face writes. All electric statistics here coincide. Tests compare both real trajectories and separately check cancellation on every seam and face basis kick. Omitting the central pulse leaves a residual.

This closes the ambiguity within a controlled menu. The stationary label comes from charge. An identical packet substituted with the same charge history remains invisible. The declared step and quantization, preparation, guards, echo, long coherent pointers, calibrated comparisons and optional terminal transfer remain supplied. No unbooked matter motion or forecast change follows.

From the research root with the model environment, omit `--archive` without the mounted release.

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_04.source_resolve
python -B -m "$m.resolve" --archive
python -B -m pytest -q --pyargs "$m.test_resolve"
~~~
