# Timing the two returns of the source-treated job

Observer 9 released one grant after observer 5 funded 96 on the bounded Level 202, seed 1477 preparation. The job paid **9→18→35→18→9**, then continued on its original flight. Observer 9 timed the outer return. Observer 18 timed its separate visit to 35 and sent two paid notices back to 9. Moving a wait from 35 to 18 gave 9 the same outer count but changed where its two notices fell.

| Additional wait | Bins at 9 for the four successive transfers | Bins at 18 | Outer/inner duration on 9’s clock |
| --- | --- | --- | --- |
| Ordinary clock programme | 0, 4, 8, 12 | 0, 3, 6, 9 | (11/5, 13/3) |
| At 35, inside the inner echo | 0, 4, 16, 20 | 0, 3, 12, 15 | (19/13, 21/11) |
| At 18, after the inner echo | 0, 4, 8, 20 | 0, 3, 6, 15 | (19/5, 7) |

The bins are measured. The ratios allow each event anywhere within its measured bin and assume uniform ticks on 9. For the two events local to 18, an earlier mark from 9 had already reached 18 before the event; 18 then sent a notice which reached 9 before its next mark. Thus 9’s own records and the matching entries at 18 enclose the inner interval without identifying either notice as the instant of the underlying event.

## Comparison with the independently purchased work lengths

Earlier purchases on this same source preparation give squared work lengths 263/384 for 9–18 and 127/192 for 18–35. Direct reciprocal propagation at one speed in that ruler, with prompt turns throughout, would give an outer/inner ratio of about **2.01756**. The nominal clocked reading exceeds 2.2. The two held placements give upper and lower bounds on opposite sides of the target, although their outer counts agree. These readings distinguish the mounted timing accounts. They give no timing verdict for the earlier uninstrumented flight. [Ruler calculation and assumptions](WORK.md) · [Protocol published before the clocked runs](PLAN.md)

## How much of the outer interval was spent travelling between 9 and 18?

The interval at 18 from **receiving** the first transfer to **sending** the fourth includes the excursion to 35 and both waits at 18. In the ordinary trial this residence took between 8 and 10 periods of 18. The full outer interval at 9 took between 11 and 13 of its periods. Before launch, 25 marks at 9 and 19 at 18 bounded the ratio of periods, 18/9, between 21/16 and 23/17 on a common affine clock calibration. Under that calibration the two one-way travel intervals together take **less than 13 − 8 × 21/16 = 5/2 periods of 9**. The corresponding bound on either held trial is **21/8**. Causality gives a nonnegative lower bound.

The reader supplies two explicit timing assignments for *every recorded word*, with the same uniform clocks on all three runs. In the first assignment the outgoing and returning 9–18 tickets each have zero travel time. In the second each takes a quarter of a 9-clock period. Every matched transmission respects causality, each local journal remains strictly ordered, and all paid clock marks have their prescribed dates. Interpolating the assignments admits arbitrarily small positive travel times as well. A reciprocal radar range in light-clock units would be half the total travel time; these records do not determine a unique range, a speed in metres per second or the residence time at 35 independently of its surrounding echoes.

## Apparatus and controls

Both clocks made separately funded, complete three-door turns. The laboratory removed each purchased deposit from the neighbouring inventory into its collector before science resumed. **These removals are supplied and have no ordinary observer transfer ticket.** Signed observer tickets cover the clock purchases, all science payments and both notices. Removing just the funded clock and report payments and their incoming tickets reproduces every original science word at every site through the eventual landing, including the later visit to 7. Ordinary release without the pilots and reversing native service also reproduce the checked books.

The programme supplies twelve permission slots between successive science payments, with one local clock purchase every three slots at 9 and every four at 18. The controls add 24 slots at the specified payer. This apparatus establishes a duration comparison under that programme. The uninstrumented flight’s timing, natural clock pacing and gravitational cause remain open.

**How regular do 9’s marks have to be?** Equal periods can be relaxed for this comparison. Suppose that within a run the longest period is at most ρ times the shortest. The outer interval contains the entire inner interval. Its two remaining pieces on the nominal programme contain at least six full shortest periods together, and the inner interval fits inside five longest periods. The outer/inner ratio is therefore greater than 1 + 6/(5ρ). Even with ρ = 1.17 this exceeds the work prediction of 2.01756. For the hold at 35 the ratio is below 1 + 10ρ/11; for the hold at 18 it is above 1 + 14/(5ρ). The two controls lie on opposite sides of the work prediction at ρ = 1.11. These are tolerances on the local period spread. The tickets alone do not establish that bound in physical units.

The [ordinary funding control](uncaptured/README.md) repeats the purchase with every deposit left on the sphere and proves when a prepayment necessarily changes the free flight.

Run `python3 -IBS read.py` for the ticket, interval and timing-witness checks, and `python3 -IBS work_prediction.py` for the independent work ruler. In the native law environment run `python -IB acquire.py` to reproduce the three trials in both service enumerations. [Clocked books](books.json.gz) · [Earlier free-flight measurements](../README.md)
