# What survives a free interruption?

**2a · OW-02 and OW-04.** Use complete Level 0 spheres with 38 workers, placement 1, stock four and ordinary settlement. Each worker dates arrivals on its receipt count. We read the ready side from the earlier signed issues. The [remote price test](README.md) uses fresh openings and a different job.

## First survey

[Protocol](PLAN.md) · [Signed books](books.json.gz) · [Check](read.py)

On seeds 0–127 use each pair of workers in different homes ready to pay collection, with disjoint working neighbours and no direct link. Eight openings qualify. Seven give one pair and one gives two. On each fresh copy give neither, either or both one grant and clear each separately. Every extra grant yields exactly one terminal debit. Its source is quiet until further contact.

The job asks for a working witness on each source's **first** issue after bidding. Test both sources together with a grant each. Repeat with the two probes in separate admissions. All nine pairs give minimum prices **2,1,1,0**. Both priorities agree. A single competing bid from any worker can change at most one untouched source. The first untouched source it reaches pays collection and that flight ends. All 38 alternatives also failed the simultaneous probe in the signed records. Funding the missing sources suffices.

Can **one** test pulse deliver both receipts? Allow every start. The lower bound still applies because both first issues must be to workers. Here are the successful starts out of 38. Both priority settings and both worker traversals give the same counts.

| Opening | Sources | Successes | Also reject both same-site controls |
| ---: | --- | ---: | ---: |
| 4 | 34, 36 | 27 | 24 |
| 16 | 33, 37 | 31 | 31 |
| 29 | 35, 36 | 31 | 28 |
| 32 | 32, 34 | 1 | 1 |
| 32 | 33, 34 | 15 | 15 |
| 60 | 33, 37 | 32 | 32 |
| 62 | 35, 36 | 13 | 13 |
| 105 | 33, 36 | 26 | 26 |
| 106 | 35, 37 | 26 | 26 |
| **Total** | | **202/342** | **196/342** |

A successful launch with both sources prepared establishes the same minimum prices. Replacing the missing preparations yields exactly that launch. In 198 of the 202 successes the test starts away from both sources. Failure of 140 launches precludes a claim about every probe. The job refers directly to the prepared sites. This motivated the [separate remote control](REMOTE_PLAN.md).

## Intervening activity

[Forecast](HOLD_PLAN.md) · [Signed books](hold.json.gz) · [Check](hold.py)

Between the preparation and the bid allow one unrelated flight to settle. In 42 of the 342 choices of interruption the blank probe pays a worker but visits neither source. The other 300 are excluded by that rule. The selected interruptions involve 1–66 working receipts summed across the workers. The signed entries during each interruption agree in all four preparation arms. At opening 4 an interruption from 33 gives 14 working receipts. A later launch from 33 now succeeds on the pair 34,36 where the uninterrupted test failed.

For each interruption test all 38 launchers again. **Predict from at most two records.** Follow the unprepared probe. If it ends anywhere besides A or B, changing only those sites cannot change its path. If it ends at A, try the same probe on the copy prepared only at A. Until that flight reaches B its path is identical to the path on the fully prepared pair. Reaching B is therefore necessary and sufficient for success. Apply the same argument with A and B interchanged.

All **1,596 forecasts** agree with the joint release. There were 639 earlier successes preserved, 644 newly successful launches and 313 failures. The missing grants give exactly the same probe books as the pair in every case. This tests persistence during other activity without assigning elapsed time to a site that heard nothing.

**Why an earlier success cannot be lost.** The argument works for any finite intervening funding that never visits either prepared site and clears completely. Compare its order with the test pulse on the fully prepared copy. [Equal-budget clearance](../../../../experiments/source_cone_geometry/free_release/ow26_closure/retained_source/shell_balance/Balance.lean#L122) gives the same combined issue count at each source in either order. Put the interruption first. It supplies zero of those issues. The probe must therefore pay at least as often there as when the probe ran first. Each source's next door is unchanged. Apply [quiet_interruption](Exits.lean) to both. An intervention that reaches a prepared site can spend the response. This reasoning concerns the local job and does not give a monotonicity rule for a remote detector.
