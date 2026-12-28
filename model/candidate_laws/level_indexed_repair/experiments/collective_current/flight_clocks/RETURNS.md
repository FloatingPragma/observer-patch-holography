# What does a three-credit return measure?

On the held complete sphere, observer 12 paid observer 23 through the same door on its credits **95, 98 and 101**. Observer 23 received the three identified tickets at **79, 80 and 83** on its own clock. The payer saw equal intervals. The neighbour saw gaps of one and three credits. These six readings come from the same free flight after a single extra grant at 12. [Native joint and serial books](held-flights.json.gz) · [Clock comparison](returns.json)

## Count every return

Use the previously measured ordinary quotas to identify the excess-current path. For each payer and each door, enroll **all** its marked issues from admission to absorption. Check the identity of every working receipt by payer, side and absolute ordinal. Test the next local credit, journal version and door whenever the path actually returns. The scope is 2a, a locally measured recurrence on the freely moving excess, and 2b, the two endpoints’ agreed payments. [Preparation and registered departure forecast](PLAN.md) · [Finite implication](Departure.lean)

| Preparation | Flights | Payer/door histories with two, three, four, five or more issues, respectively (exact multiplicities) | Flights with any third same-door issue |
| --- | ---: | ---: | ---: |
| Complete Level 0, seeds 1879 and 1901 | 80 | 0, 0, 0, 0 | 0 |
| Held complete Level 0, seed 2713, reverse priority | 38 | 384, 5, 0, 0 | 4 |
| Bounded Level 202, seed 1499, five grant comparisons | 5 | 52, 4, 0, 0 | 2 |

Across all 123 flights there were 5,076 successive visits to a previously paying station. Each such visit advanced that station’s receipt count by one and advanced its issuing door by one modulo three. There were 454 pairs of consecutive issues through the same door. Every pair was separated by three local credits and six journal entries. None of these finite flights yielded a fourth issue through any one door. The rates are exact counts over the listed preparations. Reused preparations and overlapping histories preclude interpreting them as an independent sample of lifetimes.

The station knows **in advance, conditional on three more visits**, when that door will pay again. On its first marked debit it has already received all its ordinary grants and ordinary arrivals and issued every ordinary payment. Thereafter each visit brings exactly one marked receipt and the next local entry sends the unit on. The only source of later local ticks in this preparation is the excitation’s own return. The three doors then give the three-credit period by counting visits. Stopping can defeat the unconditional forecast. On the same held background a grant at station 36 went straight to collection on door 1, ordinal 20, credit 55. [Proof of departure timing](Departure.lean) · [All finite exposures](returns.json)

## Two clocks on the same door

| Preparation | Issuer → payee | Door and ordinals | Issue credits | Receipt credits | Legs on the identified path |
| --- | --- | --- | --- | --- | --- |
| Held whole sphere, donor 12 | 12 → 23 | 1, 33–35 | 95, 98, 101 | 79, 80, 83 | 1, 9, 79 |
| Bounded 202, 51 funded against the two-unit background | 72 → 103 | 1, 583–585 | 1744, 1747, 1750 | 1665, 1667, 1670 | 2, 32, 106 |

The first pair of equal local intervals encloses 8 and 70 payments on the path. The second encloses 30 and 74. Leg counts order actual transfers. The payee’s incremental credits in both examples also count visits of this excess. The decoder identifies all those intakes in the receiving book.

These observations bound a calibration without synchronizing the clocks. For payer readings \(s_i\) and payee readings \(b_i\), allow any constant positive rate \(a\), any origin \(c\), and a per-payment residual \(d_i=b_i-a s_i-c\). The three evenly spaced payer readings cancel in the second difference, so \(d_1-2d_2+d_3=b_1-2b_2+b_3\). The range of the three residuals must be at least half the absolute second difference. For 12 → 23 it is at least **one receiving credit**, and for 72 → 103 at least **half a receiving credit**. Taking \(a=(b_3-b_1)/6\) attains each bound. The bounds exclude a constant transit residual and common affine rates together. They leave variable transport delay, variable clock response and independent internal phase open.

**A separate clock test for OW-03.** On the 12 → 23 preparation, a receiving instrument could sample a separately powered phase reference on the arrivals of tickets 33, 34 and 35. Calibrate its phase advance and one-door response using pilot pulses before the flight. Verify that the reference keeps time on a no-release trial, that consecutive observations resolve a cycle count, and that enabling it preserves all three ticket identities and their native stamps. Any independent ticks interleaved in 23’s own ordinary book would change this preparation. The reference therefore needs a separate readout with a measured connection to these arrivals. Compare the two phase increments against the pilot’s measured delay uncertainty. This uses one instrument locally and the three matching tickets. A material oscillation at the independently measured rest-energy frequency still requires a phase-sensitive response of the moving excitation itself. The period of the three-door reader alone does not fix it.

Run `python3 -IB returns.py` here with the candidate’s NumPy dependency. The reader checks the marked path, every intervening local entry and the archived output. [Reader](returns.py) · [Occurrence counts and matched ticket stamps](returns.json)

The [independent-clock experiment](bracketed_ticks/README.md) identifies three intervening ticks at Ada from the same separately funded unit on bounded Level 202. Its [whole-sphere control](relayed_marks/README.md) shows how earlier ticks can be reported during a later return.
