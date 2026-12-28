# Which clock reports distinguish two journeys?

**Level-indexed repair v0.1.** On a whole Level 1 sphere, 98 and 105
record the same local exchanges in two experiments. In one experiment
98 receives the probe twice while 105 completes a tick between those
visits. In the other, the roles reverse. Assign the two stations to
the law's existing clock slots and each can tell which happened.

The reports give a shared count on a single paid path. How much proper
time elapsed is still open, as is the final OPH repair law.

The [three-payment test](THREE.md) uses just two local books.
On a whole Level 0 release station 3 counts four ticks inside one
at 0. Then 0 counts three inside one at 3. Their product of twelve
is the largest possible for this comparison under ordinary service.

## 1 · What the two homes retained

Settle Level 1 with seed 1477, placement 1, stock four and ordinary
priorities. From that bank continue once with one extra unit at 42
and separately with one at 82. Keep the prior books, hands, pages and
reports. Trace the single available unit to collection by matching each
debit to a receipt on its directed door, checking the label and ordinal.

The ordinary readers are 0 and 7. At the two homes under study, both
lanes agree across the preparations. Station 98 adds the compact bytes
`fc f8 fd f9 fb fa` and 105 adds `fb f8 fc f9 fd fa` in both.
Even pooling the corresponding payer tickets, marks, pages, payer entry
numbers and payer credits leaves these local accounts tied. Other
stations have different books. See the [contact reader](receipts.py).

## 2b · The ticks enclose one another

The table gives reception numbers on each original's path. They
establish order. The headers give the stations' own credits.

| Grant | 98, 415 to 416 | 105, 509 to 510 | Another complete tick inside the longer interval |
|---|---|---|---|
| 42 | 358 to 368 | 363 to 365 | 96 from 360 to 362 |
| 82 | 470 to 472 | 465 to 475 | 98 from 468 to 470 |

Suppose the same complete local input gives the same positive elapsed
time on both runs. Call the displayed 98 and 105 durations a and b,
and the two additional durations c and d. A causal curve between the
outer endpoints can follow the original, spend each enclosed tick with
its station and continue along the original. If the two outer stations
each age as much as possible between their own endpoints, this gives

    a ≥ b + c
    b ≥ a + d

Adding contradicts c+d > 0. No equality of rates between stations was
needed. Even a common positive change of units within each run cancels.
If the two outer paths fall short of the greatest possible proper time,
the sum of the two shortfalls must cover c+d in common units. A new
instrument could also distinguish the inputs. The [quantitative test](BOUNDS.md)
applies a related comparison to one flight at a time.

On the [twelve clocks](../flight_kinematics/README.md) already
enrolled at bounded Level 202, using every enclosed tick raises the
required supremum of relative Lorentz factors from 21 to above 43.277
under steady individual rates in a common flat 3+1 chart. Limiting
those factors to two requires more than fourfold variation in at
least one clock's period. The books give the test, leaving the
independent motion measurement open.

## 2a · Give the two stations each other's reports

The [native replay](acquire.py) follows the [carried reference](../carried_reference/README.md)
procedure. Keep the physical addresses, lanes, payments and priorities.
Repeat the cold settlement with 98 and 105 as the named readers.
Every working station's original compact book and all 158 single-grant
continuations match the ordinary placement. The pair was found by
searching the ordinary flights. The predicted marks were fixed from
the paid paths before running the new placement.

| Grant | 98 sees 105 at its own 415 and 416 | 105 sees 98 at its own 509 and 510 |
|---|---|---|
| 42 | 508 then 510 | 415 then 415 |
| 82 | 509 then 509 | 413 then 416 |

All eight readings occurred. At either reader add the local credit
to the greatest reported credit of the other. Once the unit has visited
both, it has carried each reader's latest credit away from that reader.
No other working unit can advance either count. Every intervening relay
keeps the greater report, so the latest credit reaches the next reader.
Inductively exactly one of the two counts advances at each subsequent
named reception. **The next sum is the present sum plus one** if there
is a next reception. Its destination is a separate question.

| Readers | Launches reaching both | Scored transitions | Changes of reader |
|---|---:|---:|---:|
| 98 and 105 | 80 | 369 | 180 |
| 96 and 103 | 69 | 337 | 178 |
| 0 and 7 | 153 | 631 | 457 |

All 1,337 predictions of the next sum agree. Each row uses its own
registration. Concurrent releases can give distinct events the same
sum. With new units at 0 and 24 together, 0 records its own 580 and
7's 583. Station 7 records its own 584 and 0's 579. Both sums are
1163, and each lacks the other's new credit. Keep both coordinates.

## A forecast of the next incoming report

Use 42 and 82 for discovery. In the other 156 releases admit a case
as soon as 98 records `fc f8 fd`. At credit 415, predict the next
incoming ticket (103, 0, 159). Predict a mark of 510 if the present
report is below 509, and 509 otherwise. A missing return counts as a
miss. All 47 eligible cases returned on that ticket. The mark was
right in 45, compared with 35 for always choosing 510.

| First two reports | Next 509 | Next 510 |
|---|---:|---:|
| 507, 507 | 0 | 8 |
| 508, 508 | 1 | 26 |
| 509, 509 | 11 | 1 |

The row maxima sum to 45. A deterministic rule restricted to this
prefix and those two reports cannot do better on this menu. The misses
are grants 68 and 105. The menu was already available during discovery.
The [new preparations](INSTRUMENT.md) test a proposed additional bit,
including a failure after changing the initial bank.

## Replay

From the repository root, run the archived checks with Python and NumPy.

```sh
python -B -m model.candidate_laws.level_indexed_repair.experiments.paired_ticks
```

Add `--native` to repeat 474 individual and 471 paired grants and the
two live controls and the Level 0 tests with the candidate's C11
service. Add `--sweep` to
include all changed preparations. The [tests](../../test_paired_ticks.py)
also exercise corrupted contacts, invalid bounds and exhaustive small
interval packings.

The [books](pairs.json.gz) hold the contact chart, opening counts and
reports, all continued single-grant compact records and the named
readings in each placement. The ordinary cold fingerprint is
`0bbd0a12e356702b140516fdab211fbdaa819a04e49470f061b447adc34cecdf`.
The [reader](receipts.py) checks the compressed archive's SHA-256.
The physical-time premise in OPH-09 remains partial. No particle
identity, mass or curvature follows from the count.
