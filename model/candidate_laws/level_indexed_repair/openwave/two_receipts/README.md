# Can many deposits predict a single free track on a different opening?

**1 and 2a · OW-04 · Whole Level 0 sphere.** At worker 19's receipt 92 after a release at 26, the last three payments came from 16, 16 and 30. Will 19 pay only 10 or also 30? One payment preserves the single track. Two leave a vacancy and split the excess. A test on another opening reaches the same three payers at receipt 105. There 19 pays **only 10**.

Using the last **two** payers together with the last two signed contacts, observations on 55 releases with many deposits force the complete single tracks at seed 5007. A separate calibration for each incoming priority predicts all 38 departures, including when workers stay silent. The native single runs reproduce every new contact and visit count. This result is conditional on the local inputs and operations specified below.

[Settings](settings.json) · [Calibration](calibration.json.gz) · [Single tests](singles.json.gz) · [Reader](read.py) · [Native renewal](capture.py) · [Single-flight experiment](../free_persistence/README.md)

**Follow-up.** [When must worker 9 keep its last unit?](SILENCE.md) The same forecasts follow after erasing all visit lengths and both starting lanes from the calibration evidence.

## What was kept separate

Use placement 1, stock four at the opening, all 38 working registers and the same collectors as the [earlier experiment](../free_persistence/README.md). Take each opening to clearance. Count receipts on the individual worker's clock. Reconstruct holdings by adding grants and receipts to the opening balance and subtracting issues. Each worker now has one unit and the full label mask. Read the next door from the last debit.

In 53 calibration runs deposit one unit at each of 19 workers on one lane. In two others omit one worker, leaving 18. Admit each batch together and let it run to collection. There are 47 seeds and 54 seed–priority pairs. None is 5007. Some later visits can have only one excess still moving.

**Selection.** This is a reproduction on known paths. We used the target inputs to select calibration settings. We projected full-lane deposits on seeds 5000 through 5511 excluding 5007, tried omissions for the missing quiet visit at 11 and looked for a further opening for the start at 19. We added 7221 and the omissions at 5051 and 5087. Within each priority we repeatedly took a setting covering the largest number of still missing target inputs. No minimality is claimed. All responses in the resulting table are read from native runs. The earlier [two-site and three-site controls](../quiet_doors/README.md) address a different memory assumption on the original opening.

At 5007 use only the [settled books][base] for initialization. Deposit one unit at one worker and give no further command. Forecast all 38 possibilities for each priority. No post-deposit entry from 5007 is used to choose a response. A digest of the forecasts including both possible first lanes was fixed before the new single-run acquisition. The program checks it before reading the test file.

## What is measured and what is supplied

For each worker record the signed door entries and the change in book length across each service visit. On the sending lane the change counts issues. **A zero has a witness** because the apparatus brackets the visit. Silence between two receipts by itself would not prove a quiet visit. On the receiving lane the change counts arrivals. Both loop orders give identical records at fixed priority. The [service rule](../../RULE.md#1--substrate-and-local-transition) tells us which lane can send. Its visits have no assigned elapsed duration.

Compare deterministic responses after clearance with these inputs only.

* The worker, its current balance, next numbered door and mask, at fixed incoming priority.
* The last two contacts, each an outgoing door or incoming slot, with their order and sign.
* The last two incoming slots, even when separated by issues. The slot list identifies their senders.

Allow an arbitrary affordable count up to three. Keep the graph, rotating doors, lane schedule, complete transfers, one-unit accounting and absence of other inputs fixed. Do not give the worker a seed, a batch size, an absolute time, a grant flag or additional history. The full mask remains fixed. The reader checks each ordered issue and receipt against the books, including the receiving slot and mask. Transfer of a measured response assumes the same function on the same inputs, including on new preparations. The reference count depends on fewer inputs. The law itself sets the one-unit reserve.

| Incoming priority | Calibration runs | Distinct inputs at balances 1 and 2 | Required at 1 | Required at 2 | Missing |
|---|---:|---:|---:|---:|---:|
| Ordinary | 26 | 2,070 | 245 | 260 | 0 |
| Reversed | 29 | 2,112 | 245 | 262 | 0 |

**Finite implication.** At each forecast visit look up the count before updating any book. For the reached inputs at balance one the measured count is zero. At balance two it is one. Only the worker with the extra unit can issue. The debit leaves one there. One matching working receipt transfers the ability to issue, or collection ends it. Induction fixes the next balance, door and both histories. A first differing issue would require a different output at a measured input. This is the argument of [measured_step](../free_persistence/Single.lean#L160) restricted by induction to the visited inputs. For that lemma one may extend the visit's counts by zero at every unused balance-one argument and one at every unused balance-two argument. The extension changes no queried response. The table establishes no measurements on those unused arguments.

**Result.** The 38 single tracks per priority take 1,879 issues including collection, ranging from 13 to 81 each. The ordered sites agree between priorities even where the incoming slots differ. All 76 native comparisons agree at every cut, including the quiet ones and both books of each working transfer. This proves persistence of one transferable excess through the recorded changes of direction until absorption. It gives no survival after collection, mass, physical lifetime or stability in other geometries.

## What a longer memory can change

Add the third most recent incoming payer. Count distinct arrival inputs at balance two with two working exits whose longer history is absent from that priority's calibration after clearance. There are 14 in ordinary order and 12 in reverse. Two examples use ordinary order at 19. Change just the specified response to two payments, to 10 and 30. That leaves zero at 19 and two units at each recipient. Both rivals match all 26 ordinary **post-clearance** training runs.

* **From 0 after five handoffs.** At receipt 92, door 0 ready, the last contacts are an issue on 2 then receipt on slot 0. The last three payers are 16, 16, 10. The [5258 check](challenge.json.gz) deposits at every even worker. At receipt 93 the same inputs give one issue to 10. The opening at 5497 already defeats this rival at receipt 79 if it must apply during preparation too.
* **From 26 after 23 handoffs.** At receipt 92, door 0 ready, the last contacts are an issue on 2 then receipt on slot 2. The last three payers are 16, 16, 30. This change survives even the ordinary calibration opening books and the opening at 5007. To see this, any affected service at balance two would have an issue from door 0 following exactly those entries. The reader checks every such debit. In a [new 5129 test](extra.json.gz) deposit at every odd worker except 5. The same inputs occur at receipt 105. Only 10 is paid.

The checks exclude these two changes. Other longer memories and rules that know the source of the funding remain outside the inference. Booking a different outcome for an untouched input can matter only if that input is reached.

## Reproduction

Run **python3 -IBS read.py** here. With the native environment run **python3 -IB capture.py** for calibration and repeat with **--singles**, **--challenge** and **--extra** separately. Each checks the uncompressed records byte for byte, including the loop-order comparison. The files contain the opening books, grant list, initial lane, length changes by visit and worker, and all appended signed entries.

[base]: ../charge/junctions/return_probe/held/calibration.json.gz
