# Observer 0 can bracket the whole face tour on its own clock

Observer 0 received ticket (3, 2, 648) at credit **1922**. The next payment it received, from 7, carried observer 47's clock mark **1854**. In the meantime, 47 had received 0’s mark 1922, sent a payment from its own credit 1853, and received it back at 1854 after visits to 13 and 51. Both observers can verify this ordering by comparing their books. The dates are local to each of them.

| Bounded opening 1503, placement 11 | Observed credit | Ticket (payer, door, ordinal) | Grant in the lab’s enrollment |
|---|---:|---|---:|
| 0 receives and advances its own mark | 1922 | (3, 2, 648) | 6 |
| 47 receives and already knows 0’s mark 1922 | 1853 | (30, 1, 613) | 13 |
| 47 receives after the triangle tour | 1854 | (70, 1, 603) | 13 |
| 0 receives with 47’s mark 1854 | 1923 | (7, 0, 641) | 14 |

The actual tour in grant 13 visits 47–26–13–4–15–30–51–76–101–70–47. The outward and return *information* survives across grants. Only the tour itself uses one freely discharged unit. On opening 1502 the independently registered triangle tour lies inside **one consecutive receipt gap of 0 on all sixteen placements**. On 1503 the enclosing counts range from one to four; [the receipts](readings.json) distinguish earlier marks retained before enrollment. [Original gap registration](../ranging/source_pair/units/README.md)

## A distance bound in 0’s own units

Suppose the same reconstructed face is stationary and Euclidean during the tour, the range R between 0 and 47 stays fixed on the two connecting signals, and the full length of this causal route is at most c times D₀, the duration between the two named receipts at 0. These are properties to establish in the observers’ reconstruction. A local speed limit in unconverted relay clocks alone does not provide that bound. With different outbound and return ranges use their sum.

The outward chain must cover at least R, the tour at least the face perimeter P, and the return chain at least R. Thus **2R + P ≤ cD₀**. No duration at 47 has to be subtracted or converted to 0's units. If the six response readings determine the whole entropy-carrying area on 1503, the [prior finite implication](../ranging/source_pair/units/README.md) gives ηA₁₁ ≥ 4 ln(3). With 12√3 A ≤ P², this yields

**cD₀ ≥ 2R + √(48√3 ln(3)/η)** for **0's 1922→1923 gap**.

With η = 1/(4ℓₚ²) in nats per area and c the vacuum light speed, this requires **D₀ ≥ 2R/c + 19.114 Planck times**, rounded down. An independently measured upper bound below this threshold would exclude that combination of area, source and geometry identifications. Even with a different area reader, the positive entropy budget on opening 1502 gives the earlier RMS floor of 6.7578 Planck times for the eight odd placements’ **source-clock** gaps under the corresponding 0-frame route bound. Known positive ranges tighten the bound further. The entropy assignment and fixed-proper-volume first laws remain essential. [Route inequality in Lean](ClockRoute.lean)

## What the clocks agree on without a distance or a speed

A native payment carries the highest receipt credit it knows from each enrolled reader. At every receipt, 0 or 47 records the latest peer mark delivered so far. Starting from credit a at one reader, select the first receipt b at the other whose mark covers a, then the first receipt c back whose mark covers b. These two actual reports establish a causal round trip. A later mark covers the earlier prefix even if the earlier value was superseded in transit. Recomputing all fresh marks from the matched transfers gives 2,190 completed comparisons on 1502 and 2,477 on 1503. Several starting receipts can refer to the same returned mark. Unanswered comparisons remain in the record. If the 0 mark is suppressed in the reader control, the same receipt counts give zero confirmed round trips.

On 1503/10 a single freely moving unit in grant 36 connects two clock comparisons. Between 0's credits 1932 and 1933, 47 records credits 1905 through 1907. Between 47’s 1907 and 1908, 0 records 1933 through 1935. In any strictly causal dating with fixed positive time per credit at each home, one tick at each would have to enclose two ticks of the other. Giving the clocks separate rates and origins cannot satisfy both. If each stamp may lie inside a window of width w of its own credits, that grant alone requires w ≥ ½. This tests a stationary conversion between the two receipt clocks, even allowing arbitrary route and relay delays.

Across the full 1503/9 preparation, one tick at 0 encloses 23 at 47, and one at 47 encloses two at 0. Those two comparisons already require w ≥ 5/3. Using every fresh mark, the infimum is **13/3 local credits**. A one-credit window fails on all 32 tested preparations. The verifier constructs strictly ordered dates at width 0.001 above the computed infimum as a positive control for the two-reader comparison. If either clock on 1503/9 is instead taken at its exact integer dates, the ratio of longest to shortest dated gap of the other has infimum **46** on its doubly bracketed block. These are limits on a reconstruction from the clock books. Inferring gravitational time dilation additionally requires calibrated physical clocks on the same source and control. [Affine windows and positive dating](stamp_width.py) · [Variable gaps and scope](clock_windows.py)

The apparatus enrolls 47 in the second native reader slot before settling. The contact graph, funding, hands and transition are those of the original free-flight experiment. Every source clearing and each of the 2,048 grant histories reproduces the archived paid words. The primary measurement uses the two local books; the independent carrier replay checks their provenance. Run `acquire.py` with the simulator interpreter and `-IB`. Run `python3 -ISB read.py` and check `ClockRoute.lean` under the repository Lean toolchain. [Protocol](PLAN.md)
