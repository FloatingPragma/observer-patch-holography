# How long between deliveries of one original?

**2a and 2b · OW-27 · bounded Level 202, seed 1477.** Observer 2923 seals a page on its sixth receipt. Observer 1233 reads that original twice. Moving the one stored job from 1350 to 1852 changes the first incoming contact **from 1346 to 1124** and the interval **from two receipt ticks to one** on three schedules. The full sequence of payment contacts at 1233 stays fixed. One schedule control changes the first contact back.

[First forecast at f1e55d5134](ORIGINAL_PLAN.md) · [Deliveries](original.json.gz) · [Second forecast at cf448522db](ORIGINAL_REPEAT_PLAN.md) · [Repeated deliveries](original_repeat.json.gz) · [Native acquisition](acquire_original.py) · [Independent replay](original.py)

## Measure the job and name the signal

Start after [low](WORK_LOAD.md) with stock one and 265 initial vacancies. The earlier [exterior survey](THIRD_GRANT.md) used placement zero and carried no labels. We searched ordinary placements for an identifiable original arriving on both routes. **Placement 109797** keeps the same contacts, initial doors, vacancies, funding and order of signed contacts. It changes which five observers start with a label. This is a laboratory preparation. There is no change to [service](../../../SPEC.md#opening-and-service).

On fresh copies prepare neither job, 1350 alone, 1852 alone or both. Keep the choices from the reader. On separate copies ask whether one more unit at 1350 immediately pays 1471 and whether one at 1852 immediately pays 1719. These readings distinguish all four choices. Call the second answer Z.

Give one unit each at **2136, 2136 and 3647** with clearance between grants. Observer 2923 receives mask 20, the two labels with values 4 and 16, seals its own page and pays 2754. Identify the page by the label pair, writer 2923 and credit 6. A label pair alone cannot identify a writer because [sealing precedes copying](../../../SPEC.md#observer-notebooks-and-agreement). By the time the page reaches 1233 the packet carries three labels, mask 28.

In the first test 1233 gets that exact page on credit 3 from 1346 if Z is zero, or credit 4 from 1124 if Z is one. Those absolute credits include preparation. We explored the two single jobs before the first forecast.

## Start the interval when the page arrives

After clearance give one more unit at 1124. Repeat from the same cut with 1021 instead. Read the **incoming** page on each payment even when 1233 already has a copy. Both extra grants were chosen from the known doors before running the new deliveries.

| Jobs and schedule | Credit 3 from 1346 | Credit 4 from 1124 | Credit 5 from 1124 | First to next | Cases per priority |
|---|---|---|---|---:|---:|
| Z absent, all schedules | Page | — | Page | 2 ticks | 16 |
| Z present, 3647 first separately | Page | Page | Page | 1 tick | 4 |
| Z present, other schedules | — | Page | Page | 1 tick | 12 |
| Fifth label muted, all | — | — | — | No pair | 32 |

A dash means a payment without the original. The other schedules are the first sequence above, all three grants together, and two at 1854 followed by 3647. The 3647-first control then gives two at 2136. Reversing traversal reproduces both sets of 64 comparisons. The fifth-label control preserves the payment order. The experiment includes active handling and can redistribute the stored work.

**A clock comparison.** At credit 4 all unmuted receivers now retain the same two pages, 2923 at 6 and 1251 at 47. The next issue to 1124 and receipt back at 5 match in masks, contacts and pages. Suppose a positive duration for this final gap transfers with the retained pages and this exchange. Then the first row's interval strictly exceeds the third row's by the first row's positive gap from 3 to 4. This needs no equal duration per credit. Transfer remains a hypothesis. A clock sensitive to the older journal, the different packet at 4 or intervening waits may give different durations.

## Which part is independent of the relay description?

The acquisition records all signed postings, all arriving and retained pair pages at 1233 after low, and holders of the measured pair at survey clearance. The reader reconstructs every page from the initial labels by matching issues to receipts by directed ordinal and following local order. It checks the native copies and compares the contacts against placement zero through the survey.

Even the first packet can have several chains of earlier copies in its past. Start with length zero at the writer. Keep all prior lengths while a station holds this original. Each payment carrying it adds the sender's lengths plus one at a recipient retaining the same page. By induction these are exactly the lengths of chains carrying that original with local waiting allowed. For the first delivery from 1346 every even length **26 through 74** works. From 1124 every even length **26 through 122** works. The first incoming side and local delivery interval survive the ambiguity. Neither the number of transfers nor the interval establishes an optical delay. The second arrival can even draw on a copy already stored nearby. The [bearing test](PILOT_BEARINGS.md) still needs a physical direction calibration and a free signal.

Run `python3 -IBS original.py` here. With the law dependencies, `python3 -IB acquire_original.py --repeat` reruns both experiments and compares both archives.
