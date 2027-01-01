# Can the same travel times explain both books?

**2a and 2b · Level-indexed repair v0.1 · bounded Level 202 · seed 1486.** Observer 8 records two payments, one from 3 and one from 21. If each link takes the same time in either direction from issue to entry, five other observers can predict their order. Swapping just 8’s incoming priorities defeats that prediction. One common travel time with a wait for the incoming slot explains **all 4,096** trials.

[Native runs](ring_native.py) · [Eight settled books per trial](ring.json.gz) · [Independent replay and timing witnesses](ring.py) · [Earlier gap ratio test](../../../../../../ALTERNATING.md)

## A prediction without a spacing assumption

Use the [eight-site apparatus](../../../../../../../../experiments/tidal_shape/reply_area/three/echo/ring/pitch/transfer/list/click/arms/acquire.py). The six workers start with four units apiece. 19 and 40 start empty. No later grants. Read the circuit in this order, wrapping round to 8.

| Observer | 8 | 21 | 38 | 23 | 10 | 3 |
|---|---:|---:|---:|---:|---:|---:|
| Predecessor | 3 | 8 | 21 | 38 | 23 | 10 |
| Successor | 21 | 38 | 23 | 10 | 3 | 8 |
| Entries for the two issues | 1,3 | 3,5 | 1,3 | 3,5 | 1,3 | 3,5 |
| Entries for the two receipts | 4,5 | 1,2 | 4,5 | 1,2 | 4,5 | 1,2 |

Start each hand toward the predecessor. Give the predecessor priority at every receiver except possibly 8. Entries count from one. Each receipt pair advances the local clock by one credit. Match the original sender, door and ordinal at both ends.

In a proposed reconstruction express durations in comparable units and preserve strict local entry order. At each observer take two signed differences, successor minus predecessor. Call the issue difference $W_i$ and the receipt difference $C_i$. Let $d_{ij}$ run from the issue at $i$ to its entry at $j$. Adding local differences cancels every issue date once against its receipt calculation.

$$
\sum_i (W_i+C_i)=\sum_i (d_{i,\mathrm{prev}}-d_{i,\mathrm{next}}).
$$

Every local time origin cancels. Reciprocal link times make the right side zero even with different lengths and extra fixed costs per sender and per receiver. All six $W_i$ and five known $C_i$ are positive. Hence **8 must record 21 before 3** and that single credit must last longer than the other five receipt gaps together. The six clocks can run at different rates.

* **21 first** passes the order test. A reciprocal fit exists through settlement. The factor greater than five relative to the mean of the other gaps is a prediction of that fit class. The books give no independent duration for it.
* **3 first** rules out every such fit. With reciprocal travel and all remaining variation assigned to waiting at intake, at least one receiver’s wait for the successor exceeds its wait for the predecessor by more than the mean receipt gap. Divide the identity by six. Which observer waited remains open.

These two priority settings are supplied. The [service rule](../../../../../../../../RULE.md) determines receipt order. Neither setting measures gravity.

## Even fixed directed delays fail across a pair

Number the six sites from zero in the order above. Bit $i$ of $h$ chooses the initial hand and bit $i$ of $m$ chooses which incoming slot comes first. Zero means predecessor and one means successor. Keep any third slot fixed. Archive index $64h+m$ starts at zero.

Compare $(0,1)$ with $(0,43)$. Only 21, 23 and 3 exchange slots. All three senders 8, 38 and 10 retain byte-identical books. Sum $W$ over these senders and $C$ over their three receivers. The result is the sum of the three delays toward predecessors minus those toward successors from these senders. On the first trial the six differences are **positive** at the table entries. On the second they are **negative** at entries 10–11 of every worker. The latter contacts have directed ordinals three and two in receipt order. A stationary directed table shared across trials cannot change this sign, even with separate positive scale factors and separate sender and receiver costs. Both trials individually admit reciprocal fits. Timing that depends on the ordinal or the intake order remains possible.

## Complete classification

| Simplest fit tested for a single settled trial | Trials |
|---|---:|
| One fixed issue-to-entry delay | 3,782 |
| Different reciprocal link delays suffice where one common delay fails | 311 |
| Neither fits | 3 |

For three alternating senders and three receivers with both contacts present, six equal signs force a nonzero alternating delay sum. With reciprocal links the other three senders give its negative. Opposing requirements exclude $(0,0)$, $(63,63)$ and $(42,63)$. In the last case the contradiction needs the later entries 10–11. Each positive fit has an integer witness through settlement. In separate blocks of width 4,000, issue dates lie below 1,000. Add 2,000 for each delivery with at most one adjustment of $+64$ or $-64$ on both directions of 21–38 throughout the trial. The checker verifies every ordering inequality. These numbers exhibit possible descriptions only.

**Waiting control.** In blocks of width 20, place each sender’s issues at 0, 1, 2 as needed. Add 10 for travel and 0, 3 or 6 for the registered incoming slot. The smallest slot difference exceeds every possible issue offset. The same prescription fits all books. A slot can be skipped. Block boundaries supply no clock reading.

For ordinary priority with a common sender ranking even the slot waits can be removed from an order-only fit. Order each service’s issues in sender blocks by that ranking, respecting each sender’s door order. Add a common delay longer than the whole list. Start the next list after the last receipt. This works for every finite such history with only contact and order constraints. Independent clock comparisons can break this freedom. The [four earlier intervals](SERVICE.md) still require calibration.

Run `python3 -IBS ring.py` here. With the native dependencies, `python3 -IB ring_native.py` checks both traversals, expanded contact identities and the compressed record’s contents.
