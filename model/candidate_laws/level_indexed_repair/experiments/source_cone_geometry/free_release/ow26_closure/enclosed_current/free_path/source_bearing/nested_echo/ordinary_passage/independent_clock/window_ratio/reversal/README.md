# Two observers reverse the order of the same clock intervals

On the original bounded Level 202 passage, observer 52 receives a report, pays through door 1 and receives through inlet 1. Inside that interval Q, observer 56 pays through door 0 and receives through inlet 1, completing its interval P. Thus Q lasts longer than P, whatever positive durations the signed transfers take.

On a second preparation with the **same source purchase of 96 at home 5**, these two named observers issued and received through precisely the same doors. This time the entire Q, **plus another complete 52 interval**, fell strictly inside P. Seven ordinary single-unit purchases at 145 preceded one free release at 83. Every purchase cleared. The flight made 98 matched transfers and stopped at 235. Home 52 had no receipt in either adjacent control, with six or eight purchases. The [forecast](PLAN.md) was published [before capture](https://github.com/FloatingPragma/observer-patch-holography/commit/15eaee3831).

| Measured preparation | Named signed pages, in causal order | Implication |
| --- | --- | --- |
| Original one-unit pilot at 35, page 2 | 52:3 → 56:1 → 56:3 → 52:5 | Q strictly contains P. |
| Seven purchases at 145, release at 83 | 56:7 → 52:1 → 52:3 → 52:5 → 56:9 | P strictly contains Q and a second 52 interval. |
| Earlier source purchase of 92 at 5 | 56:23 → 52:37 → 52:39 → 56:25 | The word for door 1, inlet 0 at 56 contains the word for door 0, inlet 2 at 52. |
| One purchase at 110, release at 52 | 52:4 → 56:1 → 56:3 → 56:5 → 52:6 | The same two words reverse containment. The flight made 55 transfers to 329. With zero purchases, it made 26 to 188 and 56 was quiet. |

No single pair of durations for P and Q can transfer between these preparations. This excludes the positive additive clock and the complete-word clock, **both of which fit the earlier 380 books**, as physical calendars on this larger tested domain. The conclusion follows from the paths of signed reports and positive durations. It uses no constant signal speed, outside clock or comparison of scheduler steps. Which additional reading sets an interval's physical duration on the original passage is still open. Its three target arrivals at 35 retain their previously measured order.

Run `python3 -IBS read.py` to match both sides of each payment, read the complete local words and test each strict causal containment. `python3 -IB acquire.py` reproduces every preparatory book and final release in both service enumerations using the reference engine. [Signed books](books.json.gz) · [Archive clock-ratio theorem and counterexample](../README.md)

**Which measured detail can distinguish the intervals?** The receipt that *opens* Q used the same inlet at 52 both times. At 56, P opened with a payment from 35 in the original passage and from 83 in the new one. In the second reversal the entire interval at 56, including both inlets, agreed. At 52 the first payment came from 35 in the old exposure and from 33 in the new one. If locally identical intervals including both inlets have equal durations, the first comparison requires a longer P at 56 after 83 than after 35. The second comparison requires a longer door-0-to-inlet-2 interval at 52 after 33 than after 35.

A source-blind clock table retaining the opening inlet and the entire interval through the closing inlet survives all **407** books inspected. They include the earlier 380 and all 22 preparatory purchases and five final flights in this test. Its exact admissible range for the *original* Q/P is **(1, ∞)**. Strict integer tables attain 3/2 and 3; an equality limit and an unbounded ray, combined with either strict assignment, cover the full interval. Strict containment excludes equality on the original flight. Each home keeps the same table on all books, with its relative origin free on each purchase. This is a retrospective compatibility test: neither side of two is physically selected by that table class. [Exact integer witnesses](context_clocks.json) · [Observer-book replay](context.py)

**Many purchases on one observer’s clock.** Carry the two-inlet calendar continuously from source purchase through its later flights. Three continuations from the same 96-unit source now contradict it. Each arrow below is a signed causal path between receipt pages counted from the beginning of the source. The four-unit pilots name the funding observer and its local trigger page on the subsequent buyer-9 flight.

| Continuation | First signed order | Second signed order |
| --- | --- | --- |
| Pilot at home 2, page 4 | 52:39 → 56:25 | 56:41 → 52:65 |
| Pilot at 221, page 1 | 52:65 → 56:39 | 56:21 → 52:35 |
| Buy at 110, then release at 52 | 52:66 → 56:39 | 56:43 → 52:68 |

Add the six strictly positive differences of times at the arrow endpoints. An arbitrary relative clock origin cancels separately on each continuation. Each comparison stays inside one stage between clearances, so allowing an arbitrary shared waiting time at every clearance also changes nothing. Counting the measured words leaves **minus** the duration of 52’s sequence `03 02 03` **minus** the duration of 56’s `05 00 04`. Each is a positive interval. This excludes any clock that tries to date these continuous histories using only the opening inlet, intervening work and final inlet, even with free shared pauses. The successful per-purchase fit relied on freedom to restart the relative clocks. Independent local elapsed time during holds or additional recorded context could distinguish the intervals. [Exact six-comparison replay](continuity.py)

The same six paths bound how much two hypothetical local clock corrections would have to differ. Let δ be the extra shift of 52 relative to 56 upon entering the buyer-9 flight. If a fixed two-inlet calendar plus one such correction per stage accounts for the records, then δ for the home-2 pilot minus δ for the 221 pilot must exceed **the sum of both positive interval durations** above. Thus even a common relative shift for all continuations of that same settled source fails. The corrections are a testable clock hypothesis. Neither observer measured a numerical shift in this acquisition.
