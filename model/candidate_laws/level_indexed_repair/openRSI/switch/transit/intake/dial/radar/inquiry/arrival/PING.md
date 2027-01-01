# Can a request made after entry nine come back on the next tick?

**2a and 2b · Level-indexed repair v0.1 · bounded Level 202 · seed 1486.**
Yes. After 38 pays collector 42 at entry 9, two paid jobs can get
a new report from 21 into 38's sixth receipt. The ordinary schedule
also gives this return if funded one entry earlier. The two procedures
sometimes yield identical signed histories.

[Records](ping.json.gz) · [Native replay](ping_native.py) · [Ticket check](ping.py)
· [Clock controls](eighth.py) · [Follow-up without extra permissions](EIGHTH.md)

## What 38 can spend

Use the [eight workers](../../../../../../../relay_work/SPANS.md)
with 40 first, 21 occupied and 38 empty, opening 00020001, 66 grants
each at 40 and 19. Keep the six priorities at 23. Also try both orders
of 8 and 38 at 21. Register 38 and 21. Count local signed entries from
one. A receipt advances the observer's credit by one. An issue keeps
that credit.

On the original priority at 21 the first ten entries at both 38 and 21
agree with the corresponding prefixes in all 168 earlier histories.
Their later grant choices come after this comparison. At entry 9,
38 has received five and paid four. On a separate copy ask for six
payments from 38. The laboratory adds one unit on each refusal and
retries. All six need a unit. Repeat on another copy after entry 10,
which books 21's issue 10. The first job now succeeds unaided and the
remaining five each need one. Both tests deliver two payments apiece
to 21 and 23 and two to collection. Only the successful payments
write tickets. The bill records the laboratory's interventions.

This measures the first **usable** credit across these two cuts.
In the [kernel](../../../../../../../../service.c), booking, credit and
delivery of the report occur together. A proposed earlier intake that
cannot affect any permitted operation before booking leaves every
continuation unchanged. Induct over successive committed operations,
starting from the same spendable holdings, hands and records. Passive
waiting cannot change the next issue, reply or bill.

## A late choice with a fixed budget

Give 38 two extra units. Supply $g=0,1,2$ after its fifth receipt
(entry 8). Its next ordinary visit pays 42 and makes $g$ more issues.
Supply the remaining $2-g$ then. Before resuming ordinary service,
give 38 exactly $m=0,\ldots,2-g$ extra payment permissions. These
permissions are supplied apparatus. The $m=0$ arms are ordinary.
With $g=0$ the choice of $m$ follows the same committed entry 9 and
the same grant in all three arms.

| Payments after the collector, $g+m$ | Bill before the return | Entry at 38 on receipt six | Credit of 21 delivered there |
|---|---:|---:|---:|
| None | 4 | 10 | 5 |
| To 23 | 5 | 11 | 5 |
| To 23 then 21 | 6 | 12 | 6 |

Every bill falls by one after the return. The unfunded control also
has a bill of six but reports five. The known total matters. There
are seven arms per priority pair including this control, 84 settings
in all. Both native traversal orders agree.

With both jobs, 38:11 pays 21:9 or 21:10 and carries 38's fifth
credit. The other entry comes from 8:23. Then 21:11 pays 38:12.
With the late choice, 21 gets 8's payment first. The new report of
six therefore has a path from a decision after entry 9.

Compare the two extreme procedures $(2,0)$ and $(0,2)$. The whole
signed book and reports at 38 agree. At 21 the two receipts swap
exactly when it gives 38 priority over 8. At 23 the corresponding
pair swaps exactly when it gives 38 priority over 40. In three of
twelve priority pairs all eight signed books and both lists of
reports agree. The grants and permission logs still distinguish
the apparatuses.

## A bound on transferring the old calibration

Let $G$ measure the interval from entry 9 to receipt six at 38 and
$B$ the time it spends on final intake. The late two-job reply has
$G>B$ in any causal account where intake of the fresh report starts
after its issue. In the [serial line control](../../../../../../../relay_work/SERIAL.md)
the original arm needs $B-G\ge6$ fine units with every interval
fixed, or $B-G>3$ with the two lists timed separately. Thus preserving
both $G$ and $B$ across the choice is impossible in that control.
The difference $G-B$ must increase by more than six or three units
respectively. A model that changes its clock or service can survive.

For the [tight transfer example](../../../../../../../relay_work/CYCLE.md#a-line-can-fail-even-without-mixed-intervals)
alone, take 200,000 units per receipt at 38, 40,000 per transfer on
38–21, and one unit minimum local spacing. From entry 9 there are two
more issues at 38, two transfers and at least one local gap at 21.
Thus $80003\le G\le199999$ for the late two-job choice. The upper
bound leaves one unit after entry 8. Both endpoints fit all twelve
priority pairs. The checker dates the full books on each arm separately
and can give the same $G$ to all choices made after 9. The original
one-unit example cannot extend with that gap. These are supplied
durations. This experiment does not time an invisible stage of receipt.

Run `python3 -IBS ping.py` and `python3 -IBS eighth.py` here. With the model
dependencies run `python3 -IB ping_native.py` to reproduce the records.
