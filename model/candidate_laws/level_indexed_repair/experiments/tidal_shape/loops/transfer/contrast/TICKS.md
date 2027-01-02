# Can another observer count the rounds?

**2a and 2b · Level-indexed repair v0.1 · bounded Level 202 · seed 1477.** Observer 50 counts groups of consecutive receipts. Two other observers, 106 and 143, can compare intervals using that count. At all six endpoints of the [two-clock comparison](CLOCKS.md), the group differences give the duration ratios predicted by a separate calculation with repeatable contact and handling delays. Other receipts reveal when a report has fallen behind. This gives a common counter on selected deliveries. Its physical tick rate, proper time and the final law remain open.

## A clock made of reports

Start with the 90 purchases on B and keep them separate from twelve other purchases. In each of the twelve, after moving one unit from 46 to 14, give two extra units to one of the twelve original buyers. Use the same settled cut and priority. The search for a suitable counter used the 90 purchases. The subsequent path test used examples of misses on the twelve. All results here are retrospective.

Number the first twenty receipt groups at 50 after the cut. In 50's own book, the first receipt after an issue starts a group, as does an initial receipt. A local credit number therefore identifies a group. No price calculation enters this numbering.

* At 143 read the latest reported credit of 50. Compare it with the numbered groups at 50.
* At 106 read the latest reported credit of 77. At that credit of 77 read the report of 50, then look up its group.

The native registration at 106 follows 77. The registration at 77 follows 50 on a separate replay. The direct registration at 143 follows 50 on another. All signed books agree across registrations and both traversal orders. The comparison needs the relevant books or their reports. It does not give 106 a simultaneous second detector.

Select single receipts at 106 from 77, from credit 26 through 46, and single receipts at 143 from 106, from 16 through 24. Subtract the group number read at the first event of each series. The following spans are **counts from the reported credits**. The first column describes who gets the extra unit or units.

| Purchases | Number | 106 at 27 | 106 at 46 | 143 at 18 | 143 at 24 |
|---|---:|---:|---:|---:|---:|
| Pair plus 50 | 45 | 2 | 18 | 3 | 10 |
| Pair plus 71 | 45 | 2 | 19 | 3 | 11 |
| Two at 50 | 1 | 2 | 18 | 3 | 10 |
| Two at 71 | 1 | 2 | 19 | 3 | 10 |
| Two at any other buyer | 10 | 2 | 19 | 3 | 11 |

**Two at 71 breaks the forecast from 77.** The mark at 106[35] is 60. That would predict 18 at 106[38] and eleven rounds at 143. The actual later mark is 17 and the count at 143 is ten. The difference of long spans rises from eight to nine. The count from 50 still works at both endpoints. A single early report from 77 missed the change on the other route.

## Which intermediate readings work?

Trace the first-service payments backwards from the chosen receipt. At 106 require the path $50\to77\to106$. At 143 require the additional payment $106\to143$. Use a single shared close at each junction. The [check](ticks.py) tests that the source close of every complete path is exactly the close identified by the report. Test each comparison against the full [signed handling equations](HANDLING.md), separately per purchase.

| Reader | Readings with complete paths | Group differences agreeing with the price | Broken paths | Group differences one short |
|---|---:|---:|---:|---:|
| 106 | 625 | 625 | 11 | 11 |
| 143 | 498 | 498 | 11 | 11 |

Counts include the two origins per purchase. These readings share data. They are not independent trials. All 22 misses occur on the repeated-buyer menu. For example, with both extra units at 0, the report at 106[41] gives 13 ticks against 14 rounds. The report at 143[22] gives seven against eight. A break need not cost exactly one tick elsewhere.

## Why the transfer holds on these books

Use only the five readers 5, 14, 31, 50 and 73 for the initial calibration. For a close $x$ at $u$, set $s_x=t_x-b_u(w_x)$, subtracting its receiving adjustment. Let $h_u(w)=a_u(w)+b_u(w)$ combine the two adjustments. The first twenty closes at 50 have successive differences of $s$ all equal to a common $D$, and $h_{50}(2)=h_{50}(3)=0$. This follows by reducing each difference against the first and both charges against zero in the five readers' loop equations. Neither destination nor 77 enters. This equality concerns adjusted dates. Opposite adjustments could leave the actual dates at 50 uneven.

Now remove **every arrow in every complete test path** from the calibration of the relay delays. Keep the remaining arrows among 0, 3, 5, 14, 31, 50, 71, 73, 77, 100, 102, 106, 139 and 143. For a path $P$ let $H(P)$ sum $h_u(w_x)$ over its sending closes, including 50. The remaining loop equations give $H(P)=H(P_0)$ for every complete path to the same reader, where $P_0$ serves its first sample. The identity is tested on sums. The individual charges need not vanish.

To see what this predicts, sum $s_y-s_x=p_{uv}+h_u(w_x)$ along each removed path. The path and its reference visit the same ordered contacts. Subtraction cancels the base prices. At the receiver, both ends have width one and the same payer. If the reported groups are $k,k_0$, the result is

$$
t_{\rm end}-t_{\rm first}=(k-k_0)D+H(P)-H(P_0)=(k-k_0)D.
$$

This conclusion uses the tested paths for delivery, while their arrows have been excluded from both calibrations. The full comparison additionally gives $D=R$, with $R$ the positive round through 0 and 5, and checks strict feasibility. The argument does not assume equal handling at different widths or across purchases. It still assumes the delay equations on the test paths. It does not show that an independent freely running instrument obeys them.

## Where a complete path also fails

At 143[16] the mark of 50 is 79 on both purchases below. Continue the same comparison beyond the twenty calibrated groups. In each case the later credit still arrives by the full chain through 77 and 106.

| Extra grants | End at 143 | Later mark of 50 | Group difference | Conditional rounds |
|---|---:|---:|---:|---:|
| 0, 12, 50 | 42 | 140 | 35 | 39 |
| 0, 12, 71 | 34 | 129 | 25 | 26 |

Thus path continuity alone does not calibrate the sender. Once 50 has spent its available units it can wait without recording a receipt. A gap in service can leave consecutive receipt groups in its book. The two late controls use all the matched arrows to test the interval and the native registration to read the mark.

## Replay

Run **python -IBS ticks.py** for the [additional records](ticks.json.gz) together with the [earlier books](clocks.json.gz). For both traversal orders run **python -IB ticks_native.py** with the native dependencies. The [acquisition](ticks_native.py) checks every order before retaining the new traces.
