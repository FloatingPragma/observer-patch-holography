# Can a waiting pair date a visitor's turn?

**Yes, in units of another exposure.** On eight 1235 preparations the phase
already present between X and 4 varies by up to .210 radians within a matched
pair. The phase accumulated while both wait agrees with a prediction from
four active and two idle comparisons, .01851852 radians. The same experiment
rejects interpreting idle phase as straight distance.

[Calculation](visit_phase.py) · [Signed frequencies and predictions](visit_phase.json) · [Independent propagation](test_visit_phase.py)

## 2a · Same release, terminal comparisons only

Use [the seven named holders and sources](../row_26/charge_profile.md) of
Level 202 r13952, entry 1235, shot 0, seed 2026120202, release
`20261203-electric-seams-v1`, manifest SHA-256
`da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`.
These are simulated follow-ups. Start one visitor 1 at X, the branch at 3,
with [balanced exterior](visitor_balance.md) and zero active flux. Keep both
signs of F,R,V₀,U with three uppers and three vacancies. Each holder counts
continuing records including waits from matched release. Use a fresh copy
for each stop and setting, without earlier readings.

| Write | Active links oriented away from X | Pairs with both ends idle |
|---|---|---|
| 7 | X3,45 | 21 |
| 8 | 56,32 | X4,41,X1 |
| 9 | 21,34 | 56 |

At each pair ij stop immediately before or immediately after the write.
Record the visitor imbalance Z = Pr(i) − Pr(j). Separately measure the
signed full exchange including the electric writes, sorting by unordered
partner 0 or 4. Score a miss as zero. For distant pairs exchange along the
path and retrace all except the final edge, e.g. X3,34,X3. Equivalently
route the first endpoint to the last edge, then measure its swap sign.
This restores all intermediate labels in the exchange operator. Tree
balance fixes the corresponding field uniquely. The supplied terminal
analyser must preserve coherence between the two placements.

Immediately before analysis give j the [booked pulses](../../charts.py)
at 0 and 3, both at θ = π/6 or both at −π/6. Together they give phases
θ,−θ,0 to 1,4,vacancy respectively. This uses isolated address, an
aligned chart, the complete two-pulse word with no label read between
pulses, and a calibrated sign reference. No pulse is made in flight.

For amplitudes u,v matched by the full exchange with visitor at i,j
respectively, write C = Xₛ + iYₛ = 2 Σ ūv, extended linearly to mixtures.
For each partner the two signed means are Xₛ cos(kθ) ∓ Yₛ sin(kθ), using
positive θ here, k = 1 for vacancy and 2 for upper. Invert separately and
sum the quadratures. Reversing ij conjugates C and negates Z.

## Two clock ratios and one held prediction

For an active edge let G be the exchange angle and B half the outward
electric price difference integrated over that write. After a common
phase the visitor block is exp[i(G σₓ + B σ_z)] by the
[local comparison](../../SPEC.md#the-local-comparison). The charge at one
end moves the link from zero to unit flux magnitude independently of the
partner. Other turns act identically on the matched spectators.
For w² = G²+B² and primes denoting after, the Bloch rotation gives

    (Z−Z′, Xₛ′−Xₛ)/(Yₛ+Yₛ′) = (G,B) tan(w)/w.

Indeed the rotation through −2w gives the change as minus tan(w) times
the unit axis crossed into the sum of the two vectors. Take 0 < w < π/2
and multiply the measured vector by atan(norm)/norm. This works in both
directions of net current. On 21 the imbalance drop exceeds .65 at write 6
and is below −.08 at 9. All active readings give G = π/4, B = 1/216.

For two idle endpoints, even with active spectators between them, exchange
of those endpoints commutes with the active swaps. The two amplitudes see
the same spectator evolution. Only their difference in electric prices
remains. Measure λ = −arg(C′/C) on the short branch. Assume constant
price difference per duration on each link across these writes, additive
on outward paths, and a common exposure τₜ across the participating links
of write t. The links may have different rates. Then

    r = τ₇/τ₉ = λ₂₁(7)/(2 B₂₁(9))
    s = τ₉/τ₈ = λ₅₆(9)/(2 B₅₆(8))
    predict λ_X4(8) = 2 [B_X3(7)/r + B₃₄(9)] / s.

No price or duration enters this decoder. Both ratios are one, and the
held answer is 2/108 on every arm. A positive common gain on the three
active scores at both stops cancels, as does a fixed complex gain on each
idle coherence. Changes of phase reference between stops can mimic drift.

| Incoming phase on + arm minus − arm (rad) | F | R | V₀ | U |
|---|---:|---:|---:|---:|
| 45 before 7 | −.009980 | .003299 | −.009222 | −.092298 |
| X4 before 8 | .035517 | −.011755 | .033826 | .209805 |

U changes the 5 frequency by −.00061021 at 7 with no change of measured
neutral profile. The **incoming** coherences distinguish U already at 6,
where position reports agree. Changing the whole duration of 7 to 1.125
as a sensitivity control returns r = 1.125, s = 1 and passes the held
test. Adding .002 to the price of presence at 4 on write 8 alone leaves
both ratios at one and misses the prediction by .002.

**Resolution.** At unit gains allow 10⁻⁸ absolute error per signed mean
and imbalance including calibration. Each quadrature costs at most
c = (2+2/√3)10⁻⁸. The active denominator exceeds .08 in magnitude,
tan(w) < 1.01 and the radial atan map is 1-Lipschitz. Each recovered
action costs at most (hypot(2·10⁻⁸,2c)+2.02c)/(.08−2c) < 1.65·10⁻⁶.
For idle |C| > .045 at both ends the phase costs at most
2 asin(√2 c/.045) < 2·10⁻⁶. Taking the worst ratios on the original
runs gives errors below .00058 per ratio and .000026 on the held
residual. This is required accuracy, with no finite shot claim.

## 2b · A triangle distinguishes duration from distance

During the very same wait at 8, λ_X4, λ₄₁, λ_X1 are (2,1,3)/108. The two
three-link routes 41 and X1 differ threefold. The signed phases telescope
as differences of one scalar potential. Their magnitudes would put 4
between X and 1, whereas the [calibrated colour squares](../row_26/survey_marks.md)
are 2.894427, 6.788854 and 3.894427 respectively. Neither that noncollinear
triangle nor the [monitored contact range](visit_range.md) equals a common
rescaling of these phases.

Relative exposure is conditional on the price reference. Multiplying
durations and dividing all rates by the same factor on one preparation
changes no result. Synchronization within writes, stability in proper
units, and propagation of a light signal with a calibrated bearing remain
separate requirements.
