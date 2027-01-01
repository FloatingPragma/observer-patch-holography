# Can one sponsor read the timing difference?

**2a and 2b · Bounded Level 202, seed 1486.** Put one unit at 21 or 38. Without a probe, neither sponsor can tell which, even by pooling their complete journals over 160 turns apiece. One extra grant at relay 23 lets **40** answer from its own next gap. Each comparison uses one fixed opening. The result holds for any weighting of the two placements.

[Replay the probe](https://ldc.floatingpragma.ai/?view=openwave&experiment=single-probe) · [Native records](readout.json.gz) · [Acquisition and reader](readout.py) · [Earlier comparison across openings](OWN.md)

## The measurement

Start 40 first with doors 00020101 in order 19, 8, 21, 38, 23, 10, 3, 40. Give 19 and 40 the usual 600 units each. A sponsor counts one turn for every three issues. Give one extra unit to 8 when its receipt count first reaches at least 21, and one to 38 when its count reaches at least 10. Use the end of the local receipt group in each case.

At 23, count the groups of receipts followed by issues. Each has one arrival from 40. Over groups 21–156 in the unprobed run, 23 also sees one arrival from 38 and one from 10 **per four groups**. In each such block, 10 arrives in the second group. With the single at 21, 38 arrives alongside it. With the single at 38, that arrival comes in the fourth group. Thus 23 can already tell the placements apart. The sponsors cannot.

Give 23 one extra unit after receipt 93. In both trials this happens at group 63 with exactly 63 receipts from 40 and 15 from each side. The grant uses the same local count and has no input telling it the placement.

| Probe at 23 | Single | Turn at 40 on receipt 32 | Turn at 40 on receipt 33 | Mark from 19 on receipt 33 | Mark from 40 at 19 on receipt 35 |
|---|---|---:|---:|---:|---:|
| None | Either | 64 | 66 | 32 | 32 |
| One unit | 21 | 63 | 66 | 32 | 32 |
| One unit | 38 | 63 | 65 | 30 | 33 |

Receipt 32 tells 40 that the probe was used. Its entire journal through that receipt is identical for the two placements. On receipt 33 a three-turn gap means 21 and a two-turn gap means 38. At 19 the first difference comes on its own receipt 35. A mark is the latest receipt number carried from the other sponsor. No clock synchronisation is assumed.

**Why it works.** The extra unit lets 23 use doors 2 then 0 in group 63. Door 0 goes to 40. In group 64, 23 has one receipt in the first trial and two in the second. It uses door 1 alone or doors 1 and 2. In group 65 that leaves door 2 or door 0. Only the second trial returns a unit to 40 that soon. The first reaches door 0 in group 66.

## Controls and scope

* Remove just one preparation grant and the sponsors can distinguish the placements already without a probe. With only 8 funded, their first different receipts are 10 at 19 and 11 at 40. With only 38 funded they are 11 and 9.
* Remove both preparation grants and the unprobed journals match again. Now the grant at receipt 93 first separates the sponsor journals at receipt 34 for each. Here group 63 contains three arrivals, compared with one after the two preparation grants.
* Repeat the probe at receipt $6q-3$ for $q=8,12,16,24,32$. At the receiving sponsor, receipt $2q$ detects the probe. Receipt $2q+1$ separates the placements by the same gaps. The other sponsor first differs on receipt $2q+3$. The reader checks both priorities and all [four openings](OWN.md), including the opposite arm. Each of the 40 comparisons works on its own.

The experiment supplies the single, opening, funding and receipt triggers. These were selected by exploring schedules. The sponsors' equality includes all carried marks and local grants. The equal side totals at 23 do **not** mean equal individual arrival histories there. A classical queue with cyclic routing accounts for the distinction. This establishes a second timing measurement at a fixed opening. A relative quantum phase, a Born probability law and a physical frequency calibration remain open.

Run `python3 -IBS readout.py` here. With the simulator dependencies, `python3 -IB readout.py --native` repeats 160 releases in both service traversals. The archive contains the eight issue and receipt sequences, grant cuts, two carried report streams and digests of each complete expanded sponsor journal and its two test prefixes.

## Delaying the probe

The [recurrence checker](readout_repeat.py) matches the first 28 turns of all 16 preparations at $q=8$ to the native records. By turn 24 both preparation grants have been spent. Over the next four turns all doors and interior balances return, both carried counters everywhere rise by two, each sponsor spends ten net units and receives twice, and the probe relay receives six times. Its count by turn 28 is only 40 or 41, below the first trigger of 45. Give each sponsor ten more units at the start, record four more turns and raise the probe threshold by six. The remaining service after turn 28 then repeats the old service after turn 24, with carried marks translated by two because taking their maximum commutes with that translation. The inserted turns have identical sponsor records across placements. Induction gives the same three versus two turn gaps at receipt $2q+1$ and the later mark difference at $2q+3$ for every integer $q\ge8$, with adequate funding and memory. Turn counts here justify recurrence and require no shared measure of elapsed time.
