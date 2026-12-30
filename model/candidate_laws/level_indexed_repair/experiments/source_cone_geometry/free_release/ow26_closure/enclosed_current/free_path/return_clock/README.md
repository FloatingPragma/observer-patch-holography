# What can one clock at the launcher distinguish?

**Observer 2 reads 43 marks in one trial and one in the other.** Without the clock its two records are identical. In both it pays 9, hears back from 9 and pays 11. Two slower instruments resolve the same difference. With three launch settings each reproduces the fast count exactly.

These are paid instruments on level-indexed repair v0.1. The final law remains open. The Level 202 tests use a bounded patch. The free grant receives no forwarding subsidy. The drives, collections and release triggers are apparatus. The observers count payments. Physical clock rates remain open.

## 2a · One return on three clocks

On opening 2026 let 96 grants clear at 3 or at 7. Release one at 2. This was the largest of seven matched contrasts in the survey below. The source position changes the route. The forecast has 86 transfers before the first return in one case and two in the other. This comparison cannot attribute the difference to a change in speed along one path.

Give station 1 its own budget and collect its payments on delivery. For a slower clock give that budget instead to 4 or 6. Keep its deliveries to 1, which starts with one resident and pays through its three doors in turn. Collect all other motor payments and all payments from 1. The book at 1 confirms three driving receipts per repeated payment to 2.

Release when 2 has heard from 1 twice, seven times or thirteen times. Count marks from 1 after the launch until the first receipt from 9. Stop there. At 2 a payment from 1 takes priority over one from 9. All three triggers gave the same readings in the [registered test](DIVIDER.md).

| Source | Direct drive at 1 | Motor at 4 | Motor at 6 |
| --- | ---: | ---: | ---: |
| 3 | 43 | 14 | 14 |
| 7 | 1 | 0 | 0 |

Zero means the return preceded the next mark. The 300-grant motor controls alone gave 33 or 34 slow marks, so the complete length could give away the preparation. The [reader](divider.py) uses only the prefix through the first return.

## 2b · Remove the length clue and predict the fast count

[Before repeating the experiment](PHASE.md) we reduced each budget to 270 grants. Both source preparations now give exactly 30 marks on either slow device and 90 on the direct clock. For each trigger the controller releases on the chosen payment from 1 to 2 or after 1 pays once or twice more through other doors. This requires a supplied trigger between stations. At 2 every prefix through the launch is identical for the same trigger.

| Source | No delay | One extra issue | Two extra issues | Sum | Direct |
| --- | ---: | ---: | ---: | ---: | ---: |
| 3 | 14 | 14 | 15 | 43 | 43 |
| 7 | 0 | 0 | 1 | 1 | 1 |

All twelve triples agree. For a direct count d the forecast at offset j was the integer part of (d + j)/3. For d = 3q + r each of the three readings contributes q and exactly r contribute one more. The sum recovers d even without the offset labels. The [reader](phase.py) checks the sum and each separate forecast. Each triple uses three preparations. Both devices share the repair service and the output door. The comparison establishes count transfer on these trials. An independent proper-time standard would have to survive changes of instrument and motion.

## 2a and 2b · Transfer off the guide

The [inlet test](../../../../../../collective_current/phase_transport/radiated_phase/crest_clocks/third/on_ticket/outside/arms/survey/README.md) predicted how to date an ordinary receipt relative to a local mark. In the [free test](PLAN.md) a station H that appears twice on a known route hears clock payments from its spare neighbour K outside the route. Count the marks already received. Add one if the arriving payer ranks before K. Subtract the corrected counts at the two visits. For a launch triggered by the second mark use two as the start.

We used the [192 free routes](../README.md) on complete Levels 2 and 3 and the Level 202 patch, openings 1477 and 2026. The routes were known. The [365 clock forecasts](forecasts.json.gz) preceded the clock exposures. They cover 122 routes, including 45 intervals starting at launch. The other 70 had no eligible interval. Every corrected reading equalled half the forecast number of transfers between the two visits. In 113 cases the raw count missed.

| Level | Raw one low | Raw exact | Raw one high |
| --- | ---: | ---: | ---: |
| 2 | 16 | 73 | 24 |
| 3 | 13 | 96 | 17 |
| 202 | 7 | 83 | 36 |

The largest reading was 82 marks at 106 after launch at 9 with the 96-grant source at 3 on 202/2026. The [reader](read.py) uses only local entries and the inlet chart for the count. Deleting the clock contacts restores every ordinary book. Removing the probe restores the clock-only controls. Reversing service enumeration gives identical records. These are exact checks of finite preparations. They supply no distribution of errors on new preparations.

## Replay

Run `python -IBS read.py`, `python -IBS divider.py` and `python -IBS phase.py`. Use `python -IB acquire.py`, `python -IB motor.py` and `python -IB motor.py --sweep` for fresh native replays. The [roster calculation](predict.py) checks the earlier route forecasts before choosing any driver.

| Archive | SHA-256 |
| --- | --- |
| [Survey](books.json.gz) | `14ae6c5108e0cff3bd12866fa503b11ee68cc7dbbc0b14a404611e96adb4a77d` |
| [Slower clocks](divider.json.gz) | `3cafea66b08ecd2e822089a4f2032ad4138d6a243b6ed105ecea3435a5e9e3b2` |
| [Equal lengths](phase.json.gz) | `ebaf9a0275d9b1e5f321a71a25173426ac75085fe1564a42ec2b9e84a49a956a` |
