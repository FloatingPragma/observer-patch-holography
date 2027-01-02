# The same local grant date and two different returns to 19

**2a and 2b · OW-26/27 calibration · bounded Level 202, opening 1486.** Observer 10 reports when it received its last unit. Observers 19 and 40 report every contact. Even adding the complete signed books of 8, 21, 23 and 38 leaves a question open. **Did the payment at entry 181 of 10 precede receipt 10 at 19 in the agreed causal order?**

Observer 3 can answer with one bit. Its report settles twelve comparisons among the other seven observers. This is an ambiguity about the order established by records, before assigning physical times. The [reference service](../../SPEC.md#opening-and-service) gives an unambiguous answer when the laboratory also specifies the intervention relative to the visits. Describing it only by 10's local contact count loses information in this experiment.

[Native records](last_unit.json.gz) · [Acquisition](collect_last_unit.py) · [Independent service and causal order](last_unit.py) · [Original source comparison](ENCLOSED.md)

## What was held fixed

Use all 144 [sponsor settings](../clock/returns/MENU.md) with route equal to command, 72 per intake priority. Clear the original preparation. Count local contacts from one in the next segment, distinguishing numbered issues and receipt slots. A receipt advances the receiver's credit. The starting balances are one.

The archive already has 102 and 103 newly admitted units at 10. The first 178 contacts at 10 agree. At each of the [sixteen endpoint readings](RESETS.md#from-signed-records-to-the-one-bit-test) its balance is one lower on 102, so the two preparations give opposite parity at every reading. The first six bracketed windows at 40 match. On 102 the last receipt of 40 is 21, with the latest return dispatch from 10 at entry 174. **It misses the completion at 175.** Do not assign seven completed round trips to both preparations.

In the new trials give 102 at 10 and reserve one further unit there. Admit it at the first committed cut with 175, 176, 178, 179 or 180 contacts at 10. On another copy wait through clearance of the 102, then admit it. There is no cut just after contact 177. It and 178 are in a single visit. The unit at 180 and the unit after clearance have the same funding label at 10 and precede the same local issue.

## The four outcomes

Number each payment on its directed link from the start of the segment. Use these three payments.

| Name | Payer → receiver | Ordinal |
|---|---|---:|
| X | 10 → 3 | 48 |
| Y | 8 → 3 | 9 |
| Z | 3 → 8 | 19 |

The order column at 3 uses X and Y for the receipts and Z for the issue. Braces mean one intake. At 8 compare the issue of Y with the receipt of Z. All directed totals and the complete books of 19, 21, 38, 23 and 40 agree throughout the table.

| Last admission at 10 | Contacts 179, 180 at 10 | Contacts 111–113 at 3 | Order at 8 |
|---|---|---|---|
| At 175 or 176 | Pay 42, receive from 23 | X Z Y | Z before Y |
| At 178 or 179 | Receive from 23, pay 42 | X Z Y | Z before Y |
| At first cut with 180 | Receive from 23, pay 42 | {Y X} Z or {X Y} Z | Y before Z |
| After clearance, still 180 | Receive from 23, pay 42 | Y Z X | Y before Z |

The first row agrees with all 103 up front on every signed word. The second differs from the first at 10 alone. The prediction made before these delayed trials was that X would appear first through cut 179, then Y at cut 180. The last clause holds only under ordinary priority. Reversing priority at that cut puts X first. **The order at 8 survives both priorities.** At 3 the position of Z relative to the two receipts survives too. The choice of tests and the outcome are published together.

Why two deadlines? On 102 the balance at contact 175 is two. Receipt 176 takes it to three, enough to pay 3 and 23. With the last grant by 176 the same visit can also pay collector 42. Otherwise the next receipt from 23 comes before the collector issue. With the grant by 179 that next service can pay the collector and then 3. This keeps X on time. At 180 the collector has already been paid alone. X can meet Y in one intake, or arrive too late for the issue of Z.

The independent reader checks every possible cut for this one delayed unit. Start at the first eligible visit of 10, omitting a possible initial idle visit while all other sites lack spare stock. The four rows account for 93, 2, 2 and 6 cuts through the first clearance, including admission at the start. These are counts of service cuts for auditing, with no probability or elapsed duration attached. For both traversals the native replay checks the five named dates, every cut from 180 to clearance and the original 102 continuation. The 144 settings give two different collections of words, one per priority.

## The one report 19 needs

Restrict attention to the last two rows. Compare the seven books outside 3, with their own funding records. All agree. At 3 ask **did X come before Z?** Yes means the third row. No means the last row. This comparison locates the issue relative to X under either priority, without using the service rule to reconstruct an intake. The twelve differences below compare these two schedules.

Form the order generated by local signed contacts and matching each issue to its receipt by ordinal. Take transitive closure **before** restricting to the seven observers. Under either priority the third row adds precisely these relations to the last row, with no deletions.

| Earlier contact at 10 | Later contacts |
|---|---|
| Each of 179, 180, 181 | 55 and 56 at 8, 19 and 20 at 19 |

In particular, from receipt 1 through receipt 10 at 19, the enclosed source entries at 10 begin at 49 in ordinary priority or 50 in reverse. They end at **181** with the first grant at 180 and at **178** after clearance. In the latter case the short return through 3 and 8 gives only 177. The path through 23, 38, 21 and 8 supplies 178. For the twelve pairs the later grant leaves the events incomparable, with no reversed causal order. The laboratory's knowledge that it waited for clearance would be additional information.

**Why later ordinary service cannot recover the missing bit for the seven.** At final clearance the next lane, stock, doors, counters, masks, pages and delivery fields agree. The [native check](collect_last_unit.py) compares all service fields except the old tapes and the absolute progress counter, checks both clearance flags, a difference of six half-visits and identical funding logs. It also compares expanded journals at shift, route and command zero with thresholds 113 and 118. The old tapes differ only at 3. Ordinary [service](../../service.c) appends to them without reading earlier tape bytes. It uses the absolute visit count only modulo two. Induction therefore gives identical future output words under identical further admissions and equal visit advances. The result also holds for a policy depending only on the seven matched histories and common future readings. It does not cover active export of 3's old journal or a policy conditioned on that journal.

## What can be sampled inside a payment?

In each original interval from k−3 through k at 10 there are just three new outgoing entries, to 3, 23 and 42. There is no receipt. An outside contact strictly inside those two endpoints in the signed order would require a path back into 10, hence an intervening receipt. No such event exists. A copy of the signed prefix is possible, but ordinary continuation has no interior phase operation or energy meter. If an effective energy operator is diagonal in fixed record sectors throughout the flip and parity is a union of those sectors, the two commute. That operator alone cannot drive the parity change. A diagonal fit only at the postings leaves the interior unresolved.

The original [energy comparison](PARITY_WORK.md) uses all 103 units up front. This one-unit experiment identifies a control and a missing causal report. It supplies no independent calibration of the physical generator, its bandwidth or a service duration.

Run **python3 -IBS last_unit.py** here. With the native reference environment run **python3 -IB collect_last_unit.py**.
