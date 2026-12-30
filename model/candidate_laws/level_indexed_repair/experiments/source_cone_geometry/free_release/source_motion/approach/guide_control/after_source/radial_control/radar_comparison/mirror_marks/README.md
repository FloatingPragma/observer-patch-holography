# Each mirror reads its own turnaround

On the held far bypass, Y still sends to F first and hears from F last. While those two pulses are away, mirror F receives **no intervening clock payment** between hearing the request and issuing the reply. Mirror O receives **one**. Each observation repeats on all 144 returns at that mirror, across both forks, the two guides, both source holdings, all three starting doors, both collar widths and the later launch. [Advance comparison](PLAN.md) · [New signed records](clocked.json.gz) · [One-clock control](../README.md)

| Observer and clock on that shot | Measured interval | Independent pilot receipts inside |
|---|---|---:|
| Fork Y, pilot from P | Issue to F → direct reply from F | 1 |
| Fork Y, same P | Issue to O → direct reply from O | 1 |
| Mirror F, local pilot | Hear Y → pay Y | 0 |
| Mirror O, local pilot | Hear Y → pay Y | 1 |

F's added motor is …788049 near or …788056 far. O's is …788063 near or …788146 far. Each motor sends to its three doors 14 times per door. All pilot deposits are collected on arrival. F and O still pay only from the stock primed before launch and the one request they receive. The five shutter and release settings retain the same order for every operation in Y's book and the same closing bids as the [original measurements](../returns.json.gz). At near B the ticket mask differs from its pre-motor value in both experiments.

If each mirror's pilot ticks uniformly, F waits less than one period and O less than two. O's single intervening mark gives no positive lower bound by itself: receipt and reply can be arbitrarily close on opposite sides of that mark. The two mirrors can therefore report different counts while their physical wait ordering remains unresolved.

## The distance comparison survives three measured clocks

Here is an explicit alternative dating. Give each observer a common period for this test. Write the dates of the three stations' successive pilot receipts as j, j + 1/4 and j + 3/4 for Y, F and O respectively. These phases are a single example used across all shots. If Y fires after pilot k, assign Y's three issues dates k + 1/2 + i/128 in their recorded order, starting at i = 0. Date its first reply at k + 1 + 3/32 and its second reply, when present, 1/128 later.

Choose either mirror's one-way travel time anywhere in **(0, 1/32]** period, independently of the other. Give its request receipt that offset after Y sends and its reply issue that offset before Y hears it. Both legs then have the same transit time at that mirror. The [exact reader](read.py) checks all observed order constraints for the whole two-parameter rectangle, including strict inequalities at its open edges. Intermediate dates for every unassigned journal entry extend over the finite causal order. Different positive ranges, including any desired ratio after a common rescaling, now fit the same three clocks and two authenticated echoes. The physical ambiguity persists even when the three local clock phases are held fixed across configurations.

A stronger constraint would measure each mirror's turnaround *within* its pilot interval or force its quantitative duration by a theorem on these records. OW-26 and OW-27 retain their internal Conditional assessment. Run `python -IB acquire.py` in the simulator environment and `python -IBS read.py` for the independent check.
