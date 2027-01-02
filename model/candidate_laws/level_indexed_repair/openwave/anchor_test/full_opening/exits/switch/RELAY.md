# One delivered clock mark answers two different questions

**2a and 2b · OW-03/30.** On [the two-unit experiment](BLIND.md) at 1744, observer 9 writes **the same 42 signed entries** in every round at fixed priority. Even the operator's setting is invisible in those entries. The marks that accompany two payments let 9 tell either which appointment 34 chose or whether the two sources agree. Observer 0 controls which question is answered without learning either input from its own record.

This comparison was found retrospectively in the [signed archive](blind.json.gz). [Reader and native check](relay.py) · [What the transfer carries](FRONTS.md) · [Earlier calibration failure](README.md)

## The instrument at 9

Each time 9 receives a payment, it updates the latest credits it has heard from 0 and 11. At its third and thirteenth new receipts take the mark of **0**. Both receipts finish their intake. Subtract the earlier mark from the later one. The starts, inputs and closing payments are those of the [blind comparison](BLIND.md). The two columns change only when 0 spends the same two units on its own local clock.

| 34 | 37 | 0 acts on receipt 2 | 0 acts on receipt 3 |
|---|---|---:|---:|
| Early | Early | 14 | 14 |
| Early | Late | 13 | 14 |
| Late | Early | 13 | 13 |
| Late | Late | 14 | 13 |

For example, in the first round 9 reads 102, then either 115 or 116. The latest mark from 11 is 112 at the second comparison in all cases. In the second round the marks increase by 24. No conversion of a credit to elapsed time enters this result.

Given either setting, even if 9 kept both marks at every receipt through closing alongside the 42 signed entries, its record takes just two values, classified by this difference. With four equally weighted inputs both settings give half 13 and half 14. In the matched versus differing mixtures the first setting identifies agreement exactly. The second identifies 34's choice exactly, giving chance performance for agreement. Observer 0's signed entries, grant cuts and received clock comparisons agree across all four inputs at fixed setting.

## Is the report shared?

On its thirteenth receipt 9 gets a payment from 6 and then pays 24. At its own thirteenth receipt 24 hears from 9 and pays 27. At its thirteenth receipt 27 hears from 24. At each step the received mark of 0 strictly advances the previous one. All three can compare the same delivered pair. These are successive payments. The numbers 13 at the receivers do not represent simultaneous dates.

The ordinary journal at 9 omits past clock marks. A local before-and-after reading requires saving the earlier sample. The mark at each specified intake is already available there. Matching the signed issues and receipts also reconstructs both readings from the observers' combined original books. The native check pauses at completed intakes, verifies the marks and compares the signed pages with the uninterrupted trials. The [warning about additional inputs at 31](FRONTS.md) is why the comparison at 9 includes the relayed marks.

## Why the rule transfers to later rounds

The [paid closing sequence](BLIND.md#why-it-repeats) restores the payment rule and the next service lane. For each priority the checker verifies two finite facts for the vector of latest marks at all workers.

1. Every first input gives the same final vector.
2. Starting there, each of the eight next inputs adds 24 to both components everywhere.

All later mark updates use maxima and increments and commute with that common translation. By induction the two differences and the relay therefore repeat for any sequence of settings in the tested protocol within register capacity. There are 128 native two-round sequences across both priorities, with both traversals checked. All 256 comparisons use the same budget, 30 grants and 762 issues a round. The closing probe is unchanged.

This is an operational second reading of relative timing during a joint preparation. The choices and their weights are supplied. A classical pair of choices with communication explains the result. It establishes neither a noncommuting quantum measurement nor a freely running rest frequency. A different opening requires its own transfer test.

Run `python3 -IBS blind.py` and `python3 -IBS relay.py` here. With native dependencies use `python3 -IB relay.py --native` for the additional pauses.
