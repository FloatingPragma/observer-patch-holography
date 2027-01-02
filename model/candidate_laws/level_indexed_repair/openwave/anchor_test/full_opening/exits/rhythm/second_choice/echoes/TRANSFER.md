# Which records predict the fourth and fifth payers?

**2a and 2b · OW-03, second measurement.** Observer 4720 can spend one unit to ask either of two questions. On a separate untouched trial, collect the destinations in each worker's local order across four gaps at 4720. Those lists predict **both payer identities** on every tested preparation. A formula fitted to four gap lengths passes all 43 original starts and breaks on changed preparations.

[Before changing the preparation](TRANSFER_PLAN.md) · [Clock hypothesis](README.md) · [Native acquisition](confirm.py) · [Signed responses and original paths](confirmed_all.json.gz) · [Exact checks](transfer.py)

## Two interventions at one observer

Use the [same laboratory](../README.md). Clear 8,192 each at 732 and 2124 on bounded Level 202 opening 1477, stock one and placement zero. The original 43 starts give 4720 at least six receipts from a single released unit. On a new copy add one grant immediately after receipt two. Early yes means 4505 pays fourth. On another copy add it after receipt four. Late yes means 4941 pays fifth. In every case count **new** receipts at 4720.

Label the gaps between the first five receipts a, b, c, d. Count the original payments from one event to the next along the chain and divide each count by two. The [echo calibration](README.md) would read these as round trips on the original preparation. The comparison below needs only counts.

We chose $c^2>5bd$ for early yes and $9a>5b$ for late yes after seeing all 43 answers. A late tie gives yes only on reversed intake priority. On 3508 this predicts no twice, where the [earlier linear rule](../THREE_CLOCKS.md) misses early. On 5401 the late tie accounts for the change of answer with priority.

## Change the clearance first

Freeze both rules. Before each trial clear one more unit at another worker. Keep the first twelve distinct sets of four-gap vectors in numerical order, requiring the same starting door at 4720 and at least one eligible changed vector. Selection uses only untouched releases. Compare all changes at both priorities. The 312 cases per priority include repeated vectors and are not independent draws.

| Rule on changed cases | Ordinary | Reversed |
|---|---:|---:|
| Most common pair, 01 | 188 | 188 |
| New rule, early only | 304 | 304 |
| New rule, late only | 288 | 286 |
| New rule, both | 280 | 278 |
| Earlier rule, both | 290 | 290 |
| Ordered destinations, both exact payers | 312 | 312 |

Count each previously unseen vector once and the new rule gets 214 and 213 pairs out of 237. Within each priority, whenever all four counts agree the two answers agree in this sample. Other functions of all four counts remain possible.

**Control.** Clear a unit at 3325. On 3323 and 3508 the first two gaps are both 11 and 21, yet the answers are 10 and 01. Even three gaps can fail. At reversed priority release 5401 with and without first clearing a unit at 754. The extra clearance touches none of the workers on the route through the fourth receipt. The first three gaps are 5, 9, 16 either way. The paid fifth payer changes from 4941 to 4505. On the untouched copy the fourth gap changes from 19 to 17. That gap extends beyond the trigger. An observer needs another trial to use it.

## A finite prediction from ordered records

This second method came after the count test. It predicts the names of the payers, including distinctions between two different no answers. It has no fitted coefficients.

1. On the untouched copy between receipts two and five at 4720, write each worker's **own outgoing destinations in order**. Start two payments together at 4720. At each active worker take the next destination per payment, advancing its list. Forward an earlier return from 4720 again. Read the payer of the second return. This predicts the early experiment.
2. Between receipts four and six make fresh lists and do the same, stopping at the **first** return. This predicts the late experiment. When both payments arrive together read them in the stated local priority. The union of the two pieces runs from receipt two through six.
3. Compare with the native purchases on new copies. For example, on 5401 the late returns reach 4720 together. Reversing priority changes who pays fifth. With 754 cleared first they arrive separately and priority no longer changes that answer.

**Why the lists suffice.** In the [reference repair](../../../../../../../SPEC.md) each payment advances the next door once. Before intervention a single extra unit produces a chain. Its closed segment between the specified marks has as many incoming as outgoing transfers at every worker. Count multiplicities. Each worker other than 4720 can spend its list only by receiving. If it has exhausted that list, all its possible incoming payments in the segment have already arrived. No other worker can force an extra issue there while using its own list.

At 4720 the early segment allows three departures. Two leave initially and at most one more leaves before the second return. The late segment allows two departures, both initially. Thus there can be no first missing destination. With two live payments and finite lists, the required return must occur. The tested contacts alternate service sides. Both payments start on the same side, each advances on the next eligible service and even a shared worker can pay both. Induction therefore gives the same ordered intake as the funded experiment. This uses the two-payment service rule and no interpretation of service order as elapsed seconds.

All 86 original and 624 changed combinations of release, preparation and priority give the exact fourth and fifth payers, **1,420 identities** in all. This is a result about a choice of local measurement on matched preparations. It supplies no freely advancing phase, independent energy scale or evidence that the observer could predict the answers from its own past alone.

Run `python3 -IBS transfer.py` here for the offline check. With the model dependencies `python3 -IB confirm.py` repeats all 624 new cases, each with an untouched and two funded copies. The original signed purchases are [here](../../../../../../../openRSI/thermal/shells/PAID_RETURN.md).
