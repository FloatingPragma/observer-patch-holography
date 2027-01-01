# Can a price read before the reply predict the next payer?

**2a and 2b · Level-indexed repair v0.1, bounded Level 202, seed
1477, q97.** Keep the two [short sources](../README.md), Early
and Late, 52 paid after U51 and 54 after U52. Uj is the closing
receipt from 33 at 16 in group j. On the U52 cut, pay s = 0,1,2
at 48, m = 0,1,2 at 75 and z = 0,1 at 81. Pay the remaining
balances of 2,2,1 only after 16 has heard again from 7 following
its 246th receipt Late or 247th Early. Include both sender orders.
Use ordinary transitions. Test registration by comparing the
operation lists to ordinary copies. Start with a single passive
registration of 16 and 75. Check a second report on separate copies.

## Predictions

In the funding round after the pilot replace the 48 at 33 with
k = 25, 26 or 48, keeping Late's extra unit. Preliminary replay
of the no-81 arm on the first preparation found the threshold
on Early at 25 and the change of response at higher funding.
The other route, the 81 intervention and the reading at 7
are the new tests. Two paths from 75 meet at 16.

* At 75 expect a receipt count t = 133 + [s = 2] before the
  purchase m is spent. Its third issue is to 54 and costs
  m ≥ 135 − t. In a registration with 75, observer 16 should
  read t from 29 on its own tick 246 Late, 247 Early.
  The preceding report should be 132.
* Let h = [m + t ≥ 135] + z. At 54 predict 147 + h after
  the single intake following U52. The response to 33 costs
  at least one of the two contributions. The second contribution
  should not give a second receipt at 33.
* **On Early with k = 25** predict 16 receives from 33 on tick
  248 if h > 0. Otherwise its very next operation after 247 is
  an issue to 33 and its next receipt, at 248, is from 7.
  At k = 26, 48 or on Late expect 33 in every case. Include
  the case where z alone pays for the response. Try predicting
  the next reply from t while withholding the bid at 81.
* **Reserved test at 7.** Register 54 with 7. Match the path
  54 → 33 → 16 → 7. Expect a mark of 146 at tick 259.
  At the disputed arrival from 16 on tick 262, predict
  **146, 148, 149** for h = 0, 1, 2 respectively. Compare the
  entire prefix there through 261. With h = 0 the response
  from 54 to 33 is missing. With h = 1 the two causes should
  give the same reading at 7. Look for an independent way to
  tell them apart at the source. Compare the active 81 branch
  with the no-81 one. Read no later grants or terminal bills
  to make these predictions.
* On the original k = 48 ordinary words test both [seven local timing accounts](../../issue_pair/reverse/vary.py)
  on the complete lists, without adjusting prices. The actual
  count prediction at 7 is independent of that comparison.
  Order information alone may leave both alternatives open.

The [two-frequency implication](../../../../../../../../../../../../../../../../../../../../../../../../../../../../../../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/TwoFrequencyClock.lean)
would convert a pair of independent nonresonant phase readings
to a duration. A delivered count alone supplies no such pair.
