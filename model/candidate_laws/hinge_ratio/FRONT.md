# Can one observer tell when a pulse arrived and where it started?

[Plan](FRONT_PLAN.md) · [Prediction and reader](blind.py) · [Blind trial](blind_trial.py) · [Stream](stream.py) · [Resolution](precision.py) · [Tests](test_blind.py)

**In an unmarked stream home 63 identifies 124 of 126 single switches on Hinge Ratio from the first alarm. A second reading resolves both remaining sources in a new rotated test.** Hinge Pairs has exact cancellations. Some changes arrive late and others stay invisible within the window. Both readings use a prepared clock. The final law remains open.

## 2a · What home 63 gets

On a Level 3 sphere the controller prepares the [regular clock](PATCH.md) out to ten contacts. It may switch **one** home at distance three through nine before settlement. Allow all 126 such homes, including those with several shortest paths. Also allow a quiet preparation. The detector receives its own first two deliveries for calibration and reads three lanes at one corner. Each later reading has an unknown common positive gain. The detector has the declared pattern, chart and both candidate rules. No other home’s measurement, exterior frame, elapsed time or sender label is supplied to it.

First offer a single triple at the first possible arrival and withhold the position. Include seven quiet positions and all 252 combinations of source and law. A match means there is a possible positive scale within the reading errors. If several remain, retain them all.

| Actual law | Position unique | Source and law unique | Quiet also fits |
| --- | ---: | ---: | ---: |
| [Hinge Ratio](blind.json) | 126/126 | 124/126 | 0/126 |
| [Hinge Pairs](../hinge_pairs/blind.json) | 126/126 | 34/126 | 18/126 |

**Reading a position is different from detecting a pulse.** On Pairs three switches at each of distances four and five and six switches at each of distances eight and nine give exactly the quiet triple at the first opportunity. Their path contributions cancel. A quiet reading would have given the same position. On Ratio, homes 5 and 10 at distance three remain tied. On both laws the previously ambiguous switches 73 and 134 now identify position six. The extra information comes from specifying the family of possible pulses. An arbitrary disturbance on one lane still permits the [original alternatives](PATCH.md).

## 1 · Predicting every first arrival

Construct the ordinary triples and means on the declared disk from the [two calibration signs and phase formula](PHASE.md). Work inward from a proposed switch at distance $d$. At step $t$ keep every path reaching a home at distance $d-t$ from the receiver. The outgoing response at the first arrival can depend only on paths of minimum length. A longer path or a change that waits in memory cannot have arrived yet.

Initialize each inward lane with a change of minus twice its original first word. At an intermediate home write $x_j$ for the ordinary inputs and $\delta_j$ for the changes. Only the ordinary internal words have reached it before the front. With $U=\sum_j x_j$ and ordinary five-lane mean $m$, the shared change before signing the next inward lane is

$$
s=1+\frac{\sum_j\delta_j(2x_j+\delta_j)}{20},\qquad
\Delta Z=\frac{2(U+\sum_j\delta_j+s(5m-U))}{3+2s^2}-2m.
$$

Use $s=1$ for Pairs. Its result is exact. On Ratio combine simultaneous inputs **before** computing $s$. Apply the measured sign convention and round the change to 128 fractional bits. If every arriving change has error at most $e$, the [reflection bound](PATCH.md#how-accurate-is-the-ratio-execution) gives at most $(5/2)\sqrt3\,e$ on a selected outgoing value. The three equal corners enter on both sides. Use the larger bound $5e+2^{-129}$ per step. Only the prediction uses this reduced calculation. Both trials execute all cells and all lanes, including the exterior.

For an observed word $x$ with error $e$ and predicted value $p$ with error $r$, intersect the inequalities

$$
g(p-r)\le x+e,\qquad -g(p+r)\le e-x,\qquad g>0
$$

over the three words. Keep the candidate whenever the intersection is nonempty. This can retain alternatives when their errors are correlated. It cannot remove a compatible preparation within the bounds. All triples use the same reported error allowance, twice the nine-group enclosure bound, even for the exact control. The hidden gains in this test lie between one and two.

## Detector precision

If two ideal triples fall in the same bins of width $2^{-b}$ at gains $a\ge1$ and $a'>0$, divide the two scaled signals by $a$. They can differ by at most $2^{-b}$ per word, with unknown ratio $a'/a$. Use the same inequality test with this extra width added to the first error. Over the declared **first-arrival** catalogue, two fractional bits suffice to exclude a different position. With 25 fractional bits every Ratio preparation except 5 and 10 also excludes every other source and law. These [sufficient bounds](precision.py) assume no saturation and a separate initial calibration. They give no guarantee of noticing a change in a sequence. Negating the triple is a control. No negative copy of any of the 259 calculated triples fits the catalogue at the calculation errors.

## 2a · Finding the change in a stream

Use a fresh exterior and new gains, retaining the same disk pattern. Each release runs for nine groups. Calibrate from the first two. Round each subsequent triple with 25 fractional bits, changing gain independently between one and two. The reader receives these reports in sequence without a marker. It stops on the first reading that fits **no** quiet position. It then tries to identify that reading without using its offset. Neither quiet release raises an alarm.

| Actual law | At the first opportunity | Two groups late | No alarm through nine |
| --- | ---: | ---: | ---: |
| [Ratio](stream.json) | 126 | 0 | 0 |
| [Pairs](../hinge_pairs/stream.json) | 108 | 6 | 12 |

On Ratio all 126 alarms retain the actual hypothesis. The same 124 give a single source. On Pairs three late alarms match no first-arrival candidate and three give **only wrong candidates**. For example, the switch at 15 is five contacts from home 63. The alarm at seven originally suggested 331 or 359.

### Why the first visible change can be late

On Pairs a sign change on all contacts at one source can be moved to that home’s launch by reversing its frame throughout the execution. This leaves every other receiver unchanged under the change of coordinates. In the fixed frame the launch difference is $-4$ at the source and zero elsewhere. The signed linear wave on the disk now predicts every later reading. Write $W_{ij,t}=5^t\Delta x_{ij,t}$ for the scaled word difference and $M_{i,t}=5^{t+1}\Delta m_{i,t}$ for the scaled five-lane mean difference. The [clock recurrence](PHASE.md#the-exact-phase) gives

$$
M_0=5\Delta q,\quad M_1=BM_0,\quad M_{t+1}=25M_{t-1}+2BM_t,
\qquad W_{ij,t+1}=b_{ij}(2M_{j,t}-5W_{ji,t}).
$$

Start each $W_{ij,0}$ at $\Delta q_i$. The [integer calculation](after.py) adds the first nonzero change after cancellation. A change at distance four first appears at six in three cases. Three at distance five first appear at seven. The twelve remaining cancellations are still silent through nine. The detector must keep them possible when it hears nothing.

Adding these alternatives changes twelve response sets on Pairs. Three late signals now have unique sources, three stay tied and six timely signals gain another possible origin. Every one of the 114 visible changes retains the true source. Of these, 37 identify it uniquely. Every match gives the position of the **alarm**. A switch at distance five and a different switch at distance seven can both produce the same reading at position seven.

On the [reserved rotated chart](../hinge_pairs/rotated.json), switch each of the 27 homes at distances four and five on Pairs. All 27 alarms retain the true source under the extended comparison. Eleven identify it uniquely. Six arrive late. In the receipts the original decisions remain under `trials`. The `revisions` array replaces only the changed decisions. Offsets count from group three for scoring. They do not enter the comparison.

## 2a · Can a later reading settle the last tie?

At switches 5 and 10 the unrotated detector receives **exactly** $(-62/25,18758/20265,-62/25)$ in group three. A more precise reading of this triple cannot tell the sources apart. Looking ahead in the original runs suggested testing group five. This choice used the original comparison.

The [reserved follow-up](FRONT_PLAN.md#can-another-reading-resolve-the-ratio-tie) uses a smaller sphere to predict the distinction. Prepare the same regular pattern at Level 2 home 15. Transfer the two source locations by chart coordinates. Run the exact rational law there to delivery five. The required paths fit in the radius-five disk. The first triples coincide and the fifth lines separate even with one detector bin of uncertainty. Rotate the slot order by the declared chart turn before using the two predictions on Level 3.

The [new reader](follow.py) first applies the full stream comparison, including the fixed law’s delayed alternatives. It consults the report **two groups after the alarm** only for the stated pair. Removing that later report preserves the tie. The supplied calibration identifies the two possible addresses in the prepared chart. It gives no metrical scale linking the spheres.

On the [rotated follow-up](follow.json) the coarse sources 33 and 38 map to 21 and 26. The first alarm identifies 124 of 126 source addresses. The later comparison resolves 21 and 26. All 126 decisions match the hidden source, rule and arrival position. The quiet release raises no alarm. The coarse calibration uses seed 14130338. The Level 3 test uses seed 14130337 and a chart turn of two. Both have root zero. The result covers the declared switches on Ratio with 25 fractional bits. The fixed control’s cancellations remain.

## Scope and replay

The single-triple trial uses seed 14130334, the streams 14130335 and the rotated control 14130336. All use root zero. These repeat a controlled pattern with fresh exteriors. The local preparations overlap and the trials are not independent statistical samples. The receipts include the SHA-256 digest of every full execution under the [two replay conventions](PATCH.md#how-accurate-is-the-ratio-execution). All detector bins are determined at the stated precision.

This is a finite identification result for a known preparation class. It removes the need to match neighbours’ events in the earlier timing comparison by supplying the family of possible signals. It does not show that an ordinary observer discovers this family or that another process measures the same duration. The addresses label interventions on the supplied surface. No proper distance, independent proper time, particle identity or mass follows.

~~~sh
python -B -m model.candidate_laws.hinge_ratio.blind_trial
python -B -m model.candidate_laws.hinge_ratio.blind_trial --control
python -B -m model.candidate_laws.hinge_ratio.stream
python -B -m model.candidate_laws.hinge_ratio.stream --control
python -B -m model.candidate_laws.hinge_ratio.stream --control --rotate
python -B -m model.candidate_laws.hinge_ratio.follow
python -B -m model.candidate_laws.hinge_ratio.precision
python -B -m pytest -q model/candidate_laws/hinge_ratio/test_blind.py model/candidate_laws/hinge_ratio/test_follow.py
~~~
