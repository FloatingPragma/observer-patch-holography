# When do two preparations give the same readings?

**2a and 2b · Bounded Level 202, seed 1486.** Six observers pool their signed books. Two of them also compare how far news of one another's receipts has reached. Can they tell which of two neighbours held a unit? **In ten of 324 settings they cannot with those records.** In all ten a single calibration predicts a second rhythm, the price of a separate job and two return times. A further operation lets a relay distinguish the preparations from the relative timing of two streams, even when each late stream alone has exactly the same distribution.

[Three-grant comparison](SPLIT.md) · [Which clock offsets survive?](SPACING.md) · [Previous experiment](../README.md) · [Records](books.json.gz) · [Reader](check.py)

**Collider replays** · [Outside observers](https://ldc.floatingpragma.ai/?view=openwave&experiment=outside-books) · [Relative timing](https://ldc.floatingpragma.ai/?view=openwave&experiment=split-lead) · [Clock alignment](https://ldc.floatingpragma.ai/?view=openwave&experiment=start-offset)

[One pulse and twelve payments](visits/README.md) and [a single deposit](NINE.md) remove the need to weight grant splits when counting local visits. [Which correlations survive?](WAVE.md) · [How much can the clocks fix?](INTERVENTION.md)

## Which records are shared?

Use the [same eight workers](../../README.md). A sponsor counts a turn for each three payments it issues. A relay counts an intake each time it receives from its sponsor, grouping incoming payments between runs of issues. All readings below use those local counts.

| Sources in order | Home sponsor | Near relay | Far relay | Opposite arm | Far sponsor |
|---|---:|---:|---:|---|---:|
| 21, 38 | 19 | 8 | 23 | 10, 3 | 40 |
| 10, 3 | 40 | 23 | 8 | 21, 38 | 19 |

Both sources initially face the collector. Fix the starting doors of 19 and 40 as before and vary the four other doors independently. Start either sponsor first. This gives $2×81×2=324$ settings, each tested under both receipt priorities. On separate copies leave the source pair empty, occupy either member alone, occupy both directly, or give the first three successive grants so that it pays the collector and then its neighbour. Clear after each grant. The six other workers each start with one unit. Give the first sponsor 600 extra units, let it issue a triple, then give the other 600. Follow each for 160 turns. This specifies the release order in the experiment. It assigns no common time to the grants.

Compare the two singles within each setting. Require exact equality of the six other workers' signed issues and receipts and of the two transmitted lists of partner receipt counts at 19 and 40. Select without consulting either double.

| First sponsor | Sources 21, 38 | Sources 10, 3 |
|---|---:|---:|
| 40 | 2 of 81 | 3 of 81 |
| 19 | 3 of 81 | 2 of 81 |

The two cases at top left motivated the prediction. The other eight test it on the opposite arm or a change of start. The counts and conclusions repeat under reversed receipt priority. These are exhaustive comparisons within the menu. They give no probability for the menu itself.

**A shorter test found afterwards.** Compare just the first 18 signed entries at the near relay and the first 18 partner marks received by each sponsor. This selects the same ten. Even taking 17 entries of all eight streams leaves eleven, including a setting in which the donated period is four. The six signed books alone leave 42. Both sponsors' complete signed books and reports leave 24. No two of these eight streams suffice for this equality test.

**A single calibration run also suffices if the apparatus is known.** On the first single take the signed entries through receipt three at each sponsor and at the first worker of the opposite arm. Include the sponsors' transmitted marks. Given the pair, priority and start, [forward replay](check.py) of the known service rule distinguishes all 81 openings in each case from these prefixes. From the inferred opening it predicts the full eight signed books, both lists and both block purchases on each preparation. All 3,240 releases agree. This inverse uses the known finite menu. It is an independent calculation on these records, distinct from the [earlier frozen prediction](../README.md).

## A common prediction with a control

On a settled copy buy [one block of three issues at each source](../README.md#one-experiment-on-the-original-opening). Supply a grant only after a refusal. Test both block orders. Each complete cycle pays its neighbour once and restores its starting door. The empty pair costs seven grants. Each occupied source saves one, whatever the order. This is a separate work measurement.

At the far sponsor record a bit for a return before the next turn. Check its least period across turns 41–60 and 105–124, both directly and after subtracting the corresponding blank bit by bit. At home follow both receipts in the first four turns of each window to **the first report through the far sponsor and back**. Count home turns including waiting and forwarding.

| Preparation | Grant bill | Saving | Far period in both tests | Two home trips |
|---|---:|---:|---:|---|
| First single | 6 | 1 | 4 | 8, 10 |
| Second single | 6 | 1 | 4 | 8, 10 |
| Both direct | 5 | 2 | 2 | 8, 10 |
| Both by donation | 5 | 2 | 2 | 7, 8 |

Within the ten settings, calibrating one saved grant to a quarter cycle per far turn predicts half a cycle per turn for two saved grants. Travel still distinguishes the two doubles. Across the full 324 the bills never change. Only 26 give all four raw periods, 24 all four periods after subtraction and ten the four trip pairs. **The joint target holds exactly on the ten settings picked by the outside comparison.** The service rule predicts travel separately. No conversion from work to travel is assumed. Useful grants do not yet measure energy stored in a freely evolving excitation.

## What one grant reveals

After the far relay receives its 64th, 65th, 66th or 67th payment from its sponsor, give the relay one extra grant. Compare its two side streams, taking the source side first. Before the pulse both arrive in the same slot of a four-intake cycle. In intakes 105–124 each still arrives once per cycle. For the first single the opposite side arrives one slot earlier. For the second they coincide. The relay can also count adjacent pairs of intakes followed by four or more issues in total. It finds four versus eight such pairs in sixteen. The sponsors' signed books remain identical between singles. Their reports give **6, 6 versus 8, 10** home turns. All 80 paired comparisons agree. Paying the near relay instead breaks home book equality in all 80 and gives **8, 10 versus 7, 8**.

The first side's own timing already distinguishes the one-grant cases. The [three-grant test](SPLIT.md) preserves each full late timing distribution while reversing the relative order. It also [rules out an unchanged lead across starts](SPACING.md#what-the-phase-measurement-adds). The supplies, timing hypotheses and accessible history matter. Classical payments explain all the results here.

**Change of observer control.** Leave out the pulse and register 8 and 23. Under ordinary priority on 10/3, 8 sees a different mark from 23 by receipt seven. Under reversed priority on 21/38, 23 sees a different mark from 8 by receipt eight. The other two combinations retain equality. A replay of the matched payments checks the other opposite-parity pairs among these six workers. None of those comparisons distinguishes the singles. The two sources can always tell their preparations apart. Equality on one instrument is a testable restriction on these records. It does not identify descriptions under every possible measurement.

## Replay

Use `python3 -IBS check.py`, `python3 -IBS second.py`, `python3 -IBS split.py`, `python3 -IBS spacing.py` and `python3 -IBS alignment.py` here. For fresh native comparisons run `python3 -IB acquire.py`, `python3 -IB pulse.py` and `python3 -IB split.py --native`. Both service traversals must reproduce the [main books](books.json.gz), [one-grant and alternate records](pulse.json.gz) and [split records](split.json.gz). The traversal order and service schedule are used for replay only.
