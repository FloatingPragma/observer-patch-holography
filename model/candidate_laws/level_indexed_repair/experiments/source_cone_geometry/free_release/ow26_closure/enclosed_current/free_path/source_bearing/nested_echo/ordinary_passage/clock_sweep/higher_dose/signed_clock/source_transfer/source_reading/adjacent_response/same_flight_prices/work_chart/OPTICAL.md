# How long can a stationary travel-time chart explain the recorded order?

On the 97-unit source purchase, a fitted chart reproduces the order and the incomparable pairs among the first **five signed entries at each of nine homes**. At six entries per home this becomes impossible, even if every ordered pair of stations can have its own one-way travel time. A second obstruction uses genuine earnings on four observers’ receipt clocks and gives a quantitative bound on how much an effective delay would have to change.

The nine observers are 5, 7, 12, 16, 18, 25, 33, 35 and 52. Journal order and each numbered payment followed by its receipt determine a partial order. Reachability is calculated through the entire source run, including observers outside these nine. A signed journal entry can be a payment or a receipt. [Signed causal reconstruction](causal.py)

## Three finite fits

Assign each event a fitted date t, and each pair of stationary homes u,v a positive symmetric travel threshold ρ(u,v) with strict triangle inequalities. For every recorded precedence a→b ask for t(b)−t(a)≥ρ(u,v). For every unrelated pair ask for |t(b)−t(a)|<ρ(u,v). The rational assignments below satisfy both tests with room to spare. Relations between two events at one home have ρ=0.

| First signed pages per home | Events | Related / unrelated pairs | Smallest time slack in either test | Smallest triangle slack | Maximum absolute deviation from any of the three work rulers |
|---:|---:|---:|---:|---:|---:|
| 3 | 27 | 284 / 67 | 0.0012 | 0.3149 | <0.1867 |
| 4 | 36 | 510 / 120 | 0.0012 | 0.3137 | <0.1871 |
| 5 | 45 | 808 / 182 | 0.0012 | 0.1655 | <0.2171 |

Each row has a separate witness. We used linear programming to find thresholds near the three work-price tables, then rounded and checked all constraints with integers. Distortion is the maximum of |ρ−√W| over the 36 pairs for each squared-work ruler W at bids 6, 12 and 24, using the chosen common numerical scale. It is an upper bound for the displayed fit. The source observations come from the original purchase at 5. The independent work bids come from later copies on the specified 97 opening. Their comparison supplies a proposed calibration.

The [witness](optical_fit.json) gives every travel threshold in lexicographic order of the unordered home pairs and every event date in local page order, with denominator 10,000. Its dates and travel thresholds are fitted chart parameters. One observer’s journal fixes its local sequence. Assigning physical durations to those intervals requires another measurement.

## Why a sixth page rules out every fixed one-way threshold

Write 5₃ for the third signed event at observer 5 and ∥ for two events with no path between them in the complete signed record. Define A=ρ(5,16)+ρ(16,7) and B=ρ(5,12)+ρ(12,7). Each term uses the indicated direction.

* On the first window, 5₃→16₁→16₂→7₂→7₄. Its duration exceeds A. But 5₃ ∥ 12₂, 12₁→12₂, and 12₁ ∥ 7₄ bound that same duration strictly below B. Therefore A<B.
* On the second window, 5₆→12₄→7₅. Its duration is at least B. But 5₆ ∥ 16₃ and 16₃ ∥ 7₅ bound it strictly below A. Therefore B<A.

All eleven relations are checked from the native books. The contradiction allows asymmetric travel times and uses no triangle or work-price assumption. It excludes fixed pair thresholds as a model of exact signed reachability at stationary homes. A reconstruction that also permits influence along unrecorded channels would need a different interpretation of incomparable events.

## A bound in units of an actual observer interval

Here R denotes **receipt number** at the named station. On the same source purchase, the following relations use only the first six receipts at each of the four participating homes.

* 16:R1→7:R2→5:R4. The event 12:R3 is incomparable with both endpoints.
* 16:R2→12:R5→12:R6→5:R6. The event 7:R3 is incomparable with both endpoints.

For the first window, call A₁ the sum of the two forward thresholds from 16 to 5 through 7, and B₁ the sum through 12, evaluated at the named pairs of events. Define A₂ and B₂ using the event pairs in the second window. The first gives A₁<B₁. The second gives B₂+τ<A₂, where τ is the duration that a compatible chart assigns to observer 12's interval from its fifth to its sixth receipt. Those are consecutive signed pages 9 and 10 on that observer's own journal. Hence **(B₁−B₂)+(A₂−A₁)>τ**.

There are four direction-matched leg differences in this sum. At least one effective threshold must change by more than **τ/4** between the indicated comparisons. Equivalently, an approximation by four fixed leg values must incur an error greater than **τ/8** somewhere. These are bounds on the thresholds required to represent the recorded order and its incomparable pairs. No clock-to-seconds conversion or physical optical speed is used.

The [direct relay comparison](RELAY.md) dates the reversal on 5’s own receipt clock, independently of the cone interpretation. The [joint spatial and optical construction](LAPSE.md) realizes the positive symmetric fits with the separately priced spatial lengths.

Run `python3 -IBS optical.py` to verify all three rational witnesses, their work-price distortions, the eleven signed comparisons and the nine receipt-only comparisons with their native page numbers. [Independent integer checks](optical.py)
