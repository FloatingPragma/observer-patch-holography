# Which question can 0 recognize from its own funding record?

**2a and 2b · Three units suffice, and two cannot separate these late choices.** Of 15 possible local funding schedules up to three units, four distinguish the site if the laboratory always acts immediately. Only **two** guarantee the distinction when observer 0 knows the funding entries but cannot see silent steps. Give three together, or one followed by two. Both give a decisive reading at entry five even when receipt priority reverses.

[Earlier late choice](../../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/choice/trine/quarter/four/stream/local/late/README.md) · [Complete native replay](check.py) · [Service](../../../service.c) · [Funding](../../../continuation.py)

On a separate opening, [one received mark and a direction](MARKS.md) distinguish two fair mixtures at 0.

## Observable question and answer

Keep the earlier bounded Level 202 preparation with seed 1478. Use B with four extra units at 0 or C with ten. After clearance give one unit to 8 or 10 and let it clear. The two choices leave 0's entire prior record identical within each preparation. The laboratory knows which preparation it used. Observer 0 can also tell B from C by the length of the book.

Give 0 three units together on the cleared opening. Within the next seven entries 0 will pay 7 twice, 3 twice and 5 once. It will receive once each from 3 and 5. The **fifth entry** separates the sites.

| Earlier preparation | Late unit to 8 | Late unit to 10 |
|---|---|---|
| B | pays 7 | receives |
| C | receives | pays 7 |

With reversed priority even the first four entries and first receipt mark agree between sites. This makes the fifth entry necessary for that question if the test must work under either priority. With ordinary priority the fourth entry already differs in its sender. With equal counts of B and C, retain the earlier record. The fifth direction alone then has the same distribution at both sites.

## A faster test and its control

Give two units and fund the last one **immediately** after 0's next two entries. These first two issues to 7 and 3 are one service. The third entry is now a payment to 5 on B/8 or C/10, a receipt from 3 on B/10 or C/8. Waiting for entry three before funding erases the distinction in the entire local report. Both cuts are attainable in every case.

| Opening | Before the question, entries and receipts | At the second entry | At the third entry before funding |
|---|---|---|---|
| B | 87,718 and 43,857 | 87,720 and 43,857 | 87,721 and 43,858 |
| C | 87,730 and 43,860 | 87,732 and 43,860 | 87,733 and 43,861 |

There is a more restrictive control. Hold fixed **both** counts at the second entry, including the version in the funding log. On B/8 or C/10 the first reply from 3 goes by way of 10. Two half-visits of the native service can pass without writing anything at 0. Delay the last grant by those two half-visits and the answer matches the other site's immediate answer in every local field. For example, on B/8 with ordinary priority, compare the following charged contacts. A minus sign means 0 pays, a plus sign means 0 receives.

| Late site and last grant at version 87,720 | Entries at 0 | Two marks from 5 |
|---|---|---|
| 8, immediate | −7 −3 −5 +3 +5 −7 −3 | 17,270 and 17,273 |
| 8, delayed twice | −7 −3 +3 −5 −7 +5 −3 | 17,270 and 17,273 |
| 10, immediate | −7 −3 +3 −5 −7 +5 −3 | 17,270 and 17,273 |

A delay of one half-visit still gives the immediate answer. At the direct site no delay is possible at this cut because the next half-visit already writes the receipt. Thus the ambiguity concerns what the **recorded** setting certifies. A laboratory that commits the last grant before the next service of 0 can use the third reading. A laboratory without such a guarantee can recover a certain answer by changing the question.

## Exhausting the questions

Use ordinary service. Grant a positive integer at 0 to start, then require at least one new local entry between successive grants. Admit grants between complete half-visits. A schedule records the amounts and the number of new entries so far at each grant. Include every stop through clearance, including the clearing boundary itself. A cleared bank is stationary until funded again. The first grant starts from a cleared bank and has no earlier timing choice. No side messages, other grants, changes of priority during a run or external timing readings enter the test.

| Amounts | Local cuts after the first grant | Immediate distinction | Guaranteed from the recorded setting |
|---|---|---|---|
| 1 or 2 | none | no | no |
| 1 then 1 | 1 | no | no |
| 3 | none | yes | yes |
| 1 then 2 | 1 | yes | yes |
| 2 then 1 | one of 2 through 6 | only at 2 | no |
| 1 then 1 then 1 | 1, then one of 2 through 6 | only at 2 for the last grant | no |

These are all possibilities. One unit writes just the payment to 7. Two together write two entries in their first service. Splitting them gives a separate stop at one. Either way two units reach six entries, with each subsequent count from two through six available. In particular no policy using only the records at these stops can distinguish the site with at most two units. On this budget all earlier records agree, so conditioning the next action on those records gives the same options on both sides.

Run `python3 -IB check.py` with the reference model dependencies and a C compiler. The replay checks the archived prefix, then branches after every half-visit with an eligible version until the budget is exhausted or the bank clears. It regenerates each branch from its opening. For every recorded setting it compares the sets of possible reports at the two sites. A guarantee requires these sets to be disjoint. A report includes the signed word, received marks, opening and direct registers, retained peer information and local grants. The labels and pages at 0 stay blank. Both sites together give 112 runs per preparation, priority and traversal, **896 in total**. The answers use only the observer's book. The half-visits index the laboratory controls and carry no assumed duration.

This rules out treating the local funding version as a complete description of the fast experiment. The ordered classical replies still account for the whole comparison. It supplies neither fresh random choices nor a calibrated elapsed time.
