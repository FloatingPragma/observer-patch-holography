# Predict two clocks and two round trips after stopping the sources on a copy

**2a and 2b · Bounded Level 202, seed 1486.** On a copy, let six workers finish their outstanding payments. Then give one unit each to 8 and 23 and let them finish again. Count issues by destination separately for each stage. From these two bills the service rule predicts both periods, two report trips and two work tests at each relay on the untouched history. **No timestamps or frequencies enter the bills.** The measurement is destructive and the laboratory supplies a matched copy, the cut and the two test units.

[Observer bills](stops.json.gz) · [Native acquisition](stop.py) · [Prediction and controls](discharge.py) · [Original books and service tests](CADENCE.md) · [Replay](https://ldc.floatingpragma.ai/?view=openwave&experiment=stopped-sources)

## A comparison at the same receipt

At 8 stop just after the intake containing its 24th receipt from 19. Hold both sponsors on the copy, including when they receive money back. Try each of the six workers in turn until an entire sweep refuses. Record one count per outgoing door. Supply the two test units and repeat on that same copy. A reversed service order gives identical bills. The two preparations below differ by one initial unit at 8.

| Initial extra units | First bill | Test bill | Later periods at 19, 40 |
|---|---|---|---|
| 21, 21, 10, 10 | 111 001 001 010 110 010 | 100 000 100 101 000 000 | 4, 2 |
| 8, 21, 21, 10, 10 | 111 001 001 010 110 010 | 010 100 100 101 000 000 | 2, 2 |

Each group gives counts at doors 0, 1 and 2 of one worker, in the order 8, 21, 38, 23, 10, 3. For example, on the second bill worker 8 pays 19 in the first preparation and 21 in the second. Both clocks count one turn for three of their own issues. The sponsors need no shared time origin.

## Predicting the next comparison

The [finite closure](closure.py) enumerates 332 positions at quiet cuts, allowing waits, ties and omissions within each batch of grants. Simulating the two purchases on each gives **332 distinct pairs of bills**. Once a pair is read, continue the corresponding case for 40 turns under the original service rule with no grants. Use the [report rule](../README.md) on those payments. A sponsor carries its receipt count and retains the latest peer count received along any path. Both receipt priorities and four consecutive window centers from 12 to 15 give identical predictions. The reader computes these numbers before opening the test histories. It uses no table of measured periods or travel times.

A subtlety arises if the predictor keeps only the [80 response labels](README.md). They fix both periods, but three labels permit two different readings for work at 23. One also permits different report trips. For label (7,8) the combined bills distinguish **10 and 12 turns** from **6 and 6 turns**. The opening with extras at 8, 8 and 10 gives the first pair. Among all 332 positions, only 320 can follow a nonempty allowed grant batch and seven quiet turns. In these 320 cases each label gives a single joint prediction. This explains the three exceptions in the [earlier calibration](cadence.py). Discarding the distinction at the start gives 12 wrong joint readings in the 320 releases.

For later comparisons update the label by the announced grants alone. Each of the 99 operations in this experiment is nonempty. Use the known schedule spacing $m$ in each sponsor's own turns. At operation $j$ read each book around turn $jm+\lfloor m/2\rfloor$. At the opening read around turn 36. Each period uses eight turns. At 19 use the next two reports for the two round trips through 40. At each relay count single intakes with two or more jobs and adjacent pairs with four or more over a cycle. Here the spacing and local starting rules are supplied. [Finding the spacing from early readings](CADENCE.md) is a separate experiment.

At both 59 and 83 turns, with both receipt priorities and all 80 openings, the initial bill pair at receipt 24 predicts **320 opening and 31,680 later joint readings** exactly. Additional copies at receipts 25, 26 and 27 also predict the opening readings. In total 1,280 copies cover 320 distinct bill pairs. The two service orders check reproducibility. These are reused histories with new measurements on copies. The windows are correlated and the test design benefited from earlier work on this panel.

## Why the two stages matter

Every payment takes one unit from a worker above its reserve and follows its next door. For finite funding this process ends. A worker issuing indefinitely would send infinitely many units out of the ring. Order cannot change the completed counts. Compare any legal ordering with a complete one. Just before a worker would first exceed its complete count, it has issued as many units as in the complete ordering and received at most as many. It must refuse. Exchanging the orderings gives equality at every worker and hence at every door. This also allows test units to be served one at a time.

Pooling both stages amounts to one discharge after adding the test grant. **No fixed finite nonnegative grant vector can make that one bill predict both periods throughout the 332 cases**, even with all 18 outlet counts. Here is how the checker covers unbounded grants.

1. After the first discharge the workers have no spare units and there are 320 possible lists of next doors. Check that adding and exhausting one unit anywhere acts within those lists. Close the identity map under the six actions. There are 320 resulting maps.
2. Two grants giving the same map leave identical final doors from each starting list. Their issue counts at worker $i$ differ by $3d_i$, the extra number of complete rotations times three. Conservation gives $3d_i-d_{i-1}-d_{i+1}=g_i-g'_i$ with indices around the ring. This determines $d$ uniquely, since a nonzero component of largest absolute value cannot solve the homogeneous equation. The difference at all three outlets of worker $i$ is therefore the same $d_i$ for every start. A fixed translation of the readings cannot remove an ambiguity.
3. For each of the 320 representatives find a collision of pooled bills with different period pairs. When the stages stay separate, 85 classes suffice. A unit each at 8 and 23 is the unique smallest successful test among zero, one and two extra units. Even with just six worker totals per stage, one class succeeds for the periods, represented by one at 21, two at 38, one at 10 and two at 3. That last test is a deduction from the service rule.

## Why the bills still do not measure energy

Pool the two bills **stage by stage** across two separately prepared copies. In each row the fast and slow pairs give identical sums at every outlet in both stages, even with identical total opening grants by worker. Yet the named sponsor sees period two in both fast copies and four in both slow ones. Its partner sees one of each on either side.

| Sponsor | Fast preparations | Slow preparations |
|---|---|---|
| 19 | (38) and (21, 10) | (21) and (38, 10) |
| 40 | (38) and (23, 3) | (23) and (38, 3) |

Thus no fixed additive pricing of these outlet counts, even with separate prices in both stages and an offset per copy, can give a nonzero constant times the named frequency. The separate bills retain a predictive distinction lost in pooled work. An independent energy measurement, the identification of a freely evolving excitation and the separation of travel from waiting remain open.

Run `python3 -IBS discharge.py` here. With simulator dependencies `python3 -IB stop.py` repeats the native stops against both archives.
