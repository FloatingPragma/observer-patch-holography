# Must equal advances of a clock have equal lengths?

**Yes, within a specified class of clocks on these records.** Even if each of three readers assigns an arbitrary positive length to each of its 144 local steps, agreement across three preparations forces all lengths on a given clock to be equal. The blank alone allows uneven steps.

This is level-indexed repair v0.1. The final law remains open. [Plan](SHAPE_PLAN.md) · [Reader](shape.py) · [Five-direction experiment](LOCAL.md)

## 2a · What the readers assume

Each of 370, 520 and 284 uses its own [five-direction report](LOCAL.md). Each new report after the previous one completes a step. Keep two hypotheses explicit.

* **Repeatability.** The step length on one instrument can depend on its starting word. That same word gets the same positive length whenever it recurs on that instrument across the calibration openings. Add lengths for consecutive steps.
* **Transfer.** On each opening, clocks at the matched events are related by a positive affine map. Its scale and origin may vary between openings and pairs of clocks. A change of propagation or handling delay during a comparison could invalidate this hypothesis.

The reader takes the order of the raw words at matched events. It uses no cyclic transition table to assign their lengths or order. On the first seed, take the blank and all fifteen single purchases. Every observed word on each instrument has just one successor. Following the successors visits all 144 words in one cycle at each instrument. Give a word any cyclic index j to identify it.

## 2b · What the observations force

Call the positive length at index j on clock i \(d_i(j)\). A match of three successive reports compares two successive intervals. The ratio \(r_i(j)=d_i(j+1)/d_i(j)\) cancels the scale and the origin. Therefore the three corresponding ratios must agree. Join the three labels in a graph. Repeat for all 136 consecutive triples on each opening.

The graph has **432 vertices in one connected component**. Every ratio must be the same positive number r. Multiplying around a single cycle gives \(r^{144}=1\), hence \(r=1\). This forces a constant length on each clock. Conversely constant lengths work since each matched sequence visits successive words. The scales of different clocks can still differ. The common conversion from count to physical duration remains undetermined.

The following three separate purchases alone give a connected graph.

| Site receiving one extra unit | Path caller |
|---|---:|
| 329 | 520 |
| 527 | 284 |
| 356 | 370 |

The [reader](shape.py) finds this witness by searching the calibration subset. It is minimal among blank and single-purchase openings on this seed and range. With at most two such openings one of the three paths never changes its purchase. Its same sequence of 138 reports leaves seven step lengths unobserved, which can vary freely. The blank alone gives 136 separate triples and 24 isolated vertices. Even the steps it visits can then have unequal lengths. Assign the same alternating lengths 1 and 2 at each instrument starting with its first observed step.

For a finite tolerance, suppose the log ratios at the ends of each edge differ by at most \(\epsilon\). The full calibration graph has diameter four. All log ratios lie in an interval of width at most \(4\epsilon\). The mean on each cycle is zero. For any k successive log ratios, subtract the mean on the complementary segment. The full sum is zero, so

\[
 \left|\log\frac{d_i(j+k)}{d_i(j)}\right|
 \le 4\epsilon\,\frac{k(144-k)}{144}
 \le 144\epsilon,\qquad 0\le k\le144 .
\]

This is a sufficient bound. The graph supplies its coefficient. A physical tolerance for the ratios would need an independent comparison.

## 2b · How far does the calibration transfer?

Leave the 120 double purchases and 19 second-seed openings within the promise out of calibration. The first pair of events on each sets the affine maps. **All 18,904 further matched triples** pass using the cycles learned from the first seed. This also covers the change of priority on the second seed. These are repeated comparisons in the same openings. Both three-unit controls pass all their 272 further comparisons too. Their false origin shifts the whole sequence while preserving elapsed counts.

This identifies the only repeatable assignment of lengths up to scale in the stated class. A clock whose rate depends on unrecorded history can evade the proof. A common retiming of every physical process can preserve the recorded comparisons while changing the durations assigned to them, as in the [delay bound](../../crossing/TIME.md). Verifying the clock reports does not establish a proper metric.

## 2b · Can the records themselves enforce the transfer hypothesis?

They allow a counterexample. Give successive dispatch opportunities at a caller a separation of one and put the opposite lane halfway between. Around each dispatch place the preceding receipts and the individual issues in their recorded order in a short block. The call has a fixed position in its block. An issue reaches the other lane's next block. This supplies one possible assignment of positive contact delays, purely as a witness to the order.

Choose any one recurring word at 370. Move every block at 370 with that word later by a fixed \(a\), with \(0<a<1/2\). Choose the width of every block smaller than \(1/2-a\). All contact delays stay positive. All local orders, contents and ticket matches survive. Both changes of step length at 370 repeat across the preparations. The step entering that word has length \(1+a\), the next has length \(1-a\), and the other steps have length one. The other callers still have unit steps. Their affine correspondence to 370 fails. The dates in this argument are alternative descriptions of the same observations. The program supplies no measured duration for a dispatch opportunity.

There is also a way to state the required precision of a future comparison. Suppose on a matched leg the two dates obey \(y_j=b+c x_j+e_j\), \(c>0\), where the **total** delay departure satisfies \(|e_j|\le D\) in the receiving clock's units. Suppose each mapped source interval is at least \(m>2D\). Each received interval then differs from the mapped one by a factor between \(1-2D/m\) and \(1+2D/m\). Taking two consecutive intervals gives the graph-edge tolerance
\[
  \epsilon=\log\frac{m+2D}{m-2D}.
\]
Use the largest applicable bound across pairs. If only comparisons to 370 have this certificate, allow twice their maximum for the edge between the other two clocks by the triangle inequality. These are sufficient conditions. A bound on the total delay must include processing and propagation, and must be obtained independently of the clock agreement being tested.

Run `python -IBS shape.py` here to reconstruct the graph, find the three-opening witness and test the held reports.
