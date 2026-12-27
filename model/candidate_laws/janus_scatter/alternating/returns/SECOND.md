# Can a second vacancy fool the return clock?

**Janus Scatter · Agreement · 1, 2a and 2b.** Yes. Home 11 reported zero for six local comparisons. Its two stamps were identical. A warning based on intervening comparisons caught this mistake. In the same experiment a forecast from the first incoming tags predicted every first change of path. The final law remains open.

[Plan](SECOND_PLAN.md) · [Path calculation](traffic.py) · [Monitor](watch.py) · [Experiment](second.py) · [Counts](second.json)

## 1 · What changes the route?

Ignore which vacancy is which. Until both arrive at the same home the fixed rotation predicts the unordered occupied set. At a meeting only one tag remains. A negative tag gives the same rotation. A positive tag sends the surviving contact the other way and changes the next pair of vacancies. Trace that remaining slot back along the fixed circuit, allowing one sign reversal per transfer. This gives the first change from the opening alone. After that change the same free calculation need no longer apply.

Of 956 launches, 68 had a meeting before the last receipt. In 36 the vacancy sets changed from the fixed prediction. In one of these the change came later than the first meeting would suggest. Thus using meetings alone got 33 first changes wrong, counting a false alarm as an error. The signed rule missed none. A separate ternary replay agreed with every later input. A meeting on the final receipt has no following transfer to test.

## 2a · What the local reader can tell

At each of the 1,912 scheduled starting marks ask whether the predicted slot is vacant. Twelve were occupied. Twenty more had a vacancy but no further vacancy there before coverage ended. Of 1,880 observed pairs, 38 had a second vacancy before the expected circuit length. A repeat at the same slot cannot establish identity.

Read the [clock](README.md) at the scheduled marks even when the vacancy is missing. Separately time the next actual vacancy when both marks exist. The columns count individual comparisons.

| Marks | Overlap | Broken reference | No match | Includes truth and ties | Correct unique | Wrong unique |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Scheduled | 0 | 104 | 25 | 7 | 1,775 | 1 |
| Observed | 24 | 89 | 25 | 7 | 1,734 | 1 |

The wrong answer on both lines is the same case. At seed 49100582 the vacancies began at 2 and 102. At home 11, slot 0 was vacant on receipts 5 and 11. Both six-link reference vectors repeated. The two turns delivered from home 10 were $(+,+)$ at both marks. The tag circuits allowed 0 or 6. The turns allowed 0, 4 or 8. Only zero survived. Even if the reader rejected zero for distinct marks it would have no answer.

On deliveries 6 and 11 home 10's turn repeated the sign two deliveries back. That breaks the quarter-cycle assumption. The local monitor also checks the two reference slots between marks. Among nonoverlapping comparisons, its all-clear agreed in every case with the pooled sufficient check in the [plan](SECOND_PLAN.md). This comparison used the intervening records. A blank answer does not establish a change of rate.

## 2b · What comparing records adds

On scheduled marks two readers together obtained the correct unique delay 854 times. In 76 launches at least one had a broken reference. In 26 the intersection was empty. These figures concern the timing of the appointments themselves.

A different comparison uses no tag stamps at all. For each unordered pair of opening slots, advance both vacancies. At a meeting trace the surviving sign back through the rotations already made. If that opening tag has never been used, allow either sign. Otherwise its earlier choice fixes this one with the parity of the intervening transfers. Each branch has a consistent assignment of the independent opening tags. This is a calculation over possible preparations, not a census of random seeds.

The result gives 31,320 distinct vacancy histories. To compute the first three sets of departures from quiet, start with the homes containing exactly one vacancy. At the second publication retain only such homes whose neighbours all agreed at the first. At the third use the same test and take the symmetric difference with the first departure set. At most two neighbours can differ from quiet in either of the first two sets.

The catalogue has 28,920 signatures. The measured first three sets singled out a launch pair in 948 of 956 cases and a complete path in 893. At each subsequent receipt keep all compatible unordered pairs. Of 8,604 forecasts, 8,267 were unique. Every forecast included the actual pair. These are pooled comparisons and contact slots. No elapsed proper time, geometry or particle has been identified.

## Replay

Set up the [Collider kernel](../../README.md#replay) and run

~~~sh
python -B -m model.candidate_laws.janus_scatter.alternating.returns.second "$KERNEL"
~~~

The [counts](second.json) give the digest of all canonical Collider books checked against Python as in the [first experiment](README.md#replay). Histogram rows end with frequency. Meeting rows give first possible change and first actual change, with zero for none. Choice rows give launch and history counts. Width rows give receipt and number of possible pairs. Mark rows give expected delay, presence at each mark and next delay or zero if unavailable. Timing rows give outcome, local all-clear and pooled certificate. Joint rows omit the certificate. A mistake lists both launch addresses, the event address, both marks and the admitted counts.

The [next test](CORRECTION_PLAN.md) asks whether exceptional turns alone can correct the mistake.
