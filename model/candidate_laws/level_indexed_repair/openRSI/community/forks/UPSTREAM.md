# Can observer 25 tell which reply came first?

**2a and 2b · observer clocks and A3.** Observer 25 can identify all six previous doors and predict the complete route **one launch beyond the next** using only 45 earlier counts on its own book. Across eight releases this predicts 4,308 routes with no error. The counter resolves a choice that remains hidden even from a continuing sequence of reply bits at 0.

Use [the nested forks](../../../experiments/source_cone_geometry/free_release/ow26_closure/enclosed_current/free_path/source_cycle/order_entropy/region/recurrent/clocked_sky/boundary_capacity/area_reading/survey_geometry/modular_cost/FORKS.md) of level-indexed repair v0.1. [Signed books](../../../experiments/source_cone_geometry/free_release/ow26_closure/enclosed_current/free_path/source_cycle/order_entropy/region/recurrent/clocked_sky/boundary_capacity/area_reading/survey_geometry/modular_cost/forks.json.gz) · [Exact replay](upstream.py) · [The first clock at 25](../../shared_entropy/OUTER.md).

One deposit of 10,800 at 12 sends payments through 25, 2 and 7. The six reporting homes in order are 7, 0, 65, 33, 96 and 38. Observer 33 pays 96, 38 and 0 in turn. On each cycle a reply from 96 is followed by one from 38 in the same turn, one turn later or two turns later. Call the lag $d=0,1,2$. Each choice has 120 different lists of last issues. The last two give identical cyclic sequences of replies from 33 to 0, up to rotation.

## A comparison without either lower name

Between successive receipts from 2, find 25's first issue to 2. Count issues strictly after that issue and before the second receipt. Write the count as $w$. The following are counts per complete recurring cycle of 120 windows.

| Lag $d$ | Windows with $w=5$ | Windows with $w=4$ and another 4 exactly ten windows later |
|---:|---:|---:|
| 0 | 2 | 0 |
| 1 | 1 | 0 |
| 2 | 1 | 1 |

The distributions of **all** ten-count words agree for lags 1 and 2. The last column uses eleven positions. For an invariant mixture the first mean count minus one gives the weight of lag 0, the second gives the weight of lag 2. Take the remainder for lag 1. Thus 25 can recover the full deficit $\ln3-H(d)$ of the [fork theorem](THEOREM.md) from those two average counts. This needs sampling the mixture. One launch cycle reveals its own lag.

## How to make the prediction

Use the [separation proof](../../../experiments/source_cone_geometry/free_release/ow26_closure/enclosed_current/free_path/source_cycle/order_entropy/region/recurrent/clocked_sky/boundary_capacity/area_reading/survey_geometry/modular_cost/FORKS.md#why-the-longer-trips-still-clear). Compute the 360 legal lists and trace the next trip from 7 to collection or return to 2 on each. For an ordinary return of length $m$ use $w=\max(3,(m+1)/2)$, for collection use 6. There is one exception per lag-0 cycle. The eleven-issue return has count 6, and the **next** trip has count 3 even though it collects. The reply from 7 and the additional payment from 25 both reach 2 in time to pay 25 and launch again in the same visit. That next launch starts before 25 hears the repayment. The [reader](upstream.py) checks the rule directly for every completed window in the eight books. Use of this rule beyond the tested supply needs a separate timing check.

At each position save the previous 45 counts as a key and the six last issue doors at this position as its value. All keys differ. With 44 counts there are 359 keys. Lists **121011** and **122211** then agree on the key and give next counts 4 and 5. This proves minimality for recovering the six doors from a consecutive count window on these cycles.

**One bit per window.** Keep only the parity of $w$. The last 51 bits suffice for every list. No fixed binary encoding of an individual count works in 50. The reader enumerates the seven nonconstant partitions of the four possible counts up to complement. Only parity works in 51. The binary and full counters agree on all the forecasts below.

**Check that the prediction precedes the launch.** Number the first launch at 2 and the first window at 25 by 1. The window ends at receipt 2 from 2. For launch $j$ use the 45 counts ending at window $j-2$. Look up the list for $j-1$, advance once, then predict the whole trip for $j$. At 25 the prediction is indexed by its own window count. At 2 locate the last credit from 25 before launch $j$ and match its issue by ordinal. In every tested case this issue is strictly after the forecast at 25. Using the count ending one window later would lose that evidence ten times. Delivery of the forecast to 2 is a separate question.

Keep every launch from 67 through the last. The first 20 windows are omitted for the count reader and 14 for the parity reader. At seeds 1477, 1901, 2026 and 2 the check covers 539, 538, 538 and 539 launches respectively under each receipt priority. For verification only, follow the directed payments through the other books and compare every last door, path and exit. Run `python3 -IBS upstream.py`. The clock uses signed entries. The test gives no conversion to proper time.
