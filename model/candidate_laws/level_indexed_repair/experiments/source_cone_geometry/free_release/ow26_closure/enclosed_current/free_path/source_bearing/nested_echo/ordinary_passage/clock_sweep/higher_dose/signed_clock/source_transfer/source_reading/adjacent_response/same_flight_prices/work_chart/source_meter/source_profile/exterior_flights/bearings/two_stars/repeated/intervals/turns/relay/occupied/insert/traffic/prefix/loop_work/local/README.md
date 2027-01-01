# One report predicts the next payer and the answer on a second clock

**2a and 2b · Level-indexed repair v0.1, bounded Level 202, q97,
seed 1477.** At tick 247 observer 16 hears from 29. With one
unit supplied at 75, the report from 75 can be **133 or 134**.
In the first case 16 next hears from 7. In the second case it
next hears from 33. Both receipts are tick 248 on 16's clock.
The prediction uses the Early preparation with 25 units at 33
and no extra funding at 81. This setting was seen in a preliminary
replay before the [plan](PLAN.md).

The comparison pays for a specific response. It uses the two
previous reports at 16 and known laboratory settings. It needs
no elapsed time outside the observers' records. The [older
measurement](../LATER.md) used payments through final clearance.
Here all the decisions can be checked before the later grants.

## Where the price comes from

Use the two short source preparations of the [previous experiment](../README.md).
The funder gives 52 one unit after U51 and 54 one after U52.
At U52 also give s = 0, 1 or 2 units to 48, m = 0, 1 or 2 to
75 and z = 0 or 1 to 81. On the ordinary copies the remaining
balance of each budget is held until after the next return
from 7 following 16's receipt from 29. The bills at settlement
agree across these choices at fixed preparation and funding.

    75 → 48 → 29 → 16     report first
    75 → 54 → 33 → 16     response if funded
    81 → 54                second way to fund the response
    16 → 29 → 48 → 75     answer back

1. At the cut, 75 has one retained unit. It hears from 54,
   and also from 48 if s = 2. The count at 75 is now t = 133
   or 134. Its next three payments would go to 48, 104 and 54
   in that order. Each costs one. The first always goes out.
2. At 16 the report arriving via 7 reads 132. The next, via
   29, reads t. Their difference is the number of receipts
   available at 75 before those three payments. Thus the
   minimum extra funding at 75 for the third payment is
   **3 − (t − 132)**. This is an independent reading of a
   price from another route. The [replay](relay.py) checks
   the difference against the actual credits and issues at 75.
3. Call the number of contributions h. One comes from 75 if m
   meets the price. Another comes from 81 if z = 1. At 54
   the balance before those contributions is three, including
   the receipt from 33. Its order is 75, 81, 33. It can pay
   33 exactly when h is positive. Two contributions still
   produce only one payment to 33 in that group.
4. On Early with 25 units, 33 enters the decisive intake
   with one unit. It hears from 16 and 52. The extra receipt
   from 54 is needed to pay all three doors, 54, 52 and 16.
   Without it, 16 issues three times after tick 247 and its
   next receipt comes from 7. With it, 16's next entry is
   the receipt from 33. At 26 or 48 units there is enough
   already. On Late, 33 pays 16 first and the question is
   decided at 16's tick 247, one tick earlier.

## A prediction that can fail

The [plan](PLAN.md) distinguishes the preliminary observations
from the new tests. Both sources, three budgets at 33, Early and
Late, and 18 choices of s, m, z give 216 settings. The two
sources reproduce identical comparison records, leaving 108
distinct settings. These are deterministic checks with shared
prefixes.

| What 54 receives in addition to 33 | 16's next payer on Early at 25 | Count at 54 | Report at 7 on tick 262 | Settings over all budgets |
|---|---|---:|---:|---:|
| Neither | 7 | 147 | 146 | 60 |
| Exactly one | 33 | 148 | 148 | 108 |
| Both | 33 | 149 | 149 | 48 |

The [reader](read.py) checks every setting. On the separate
registration of 54 with 7, the complete prior record at 7
through tick 261 agrees within each preparation. At 262 it
hears from 16, the middle receipt between 0 and 18. When
54 pays, its count comes via 33 and 16. When 54 cannot pay,
**146 is the old report**. Observer 7 distinguishes the
number of contributions here. It cannot tell which single
payer supplied the unit. Observer 54 can, by the incoming door.

The latest counts from 54 at 7 are 146 on ticks 259, 260 and
261. The table value persists at 262 and 263. Retaining only
the sector of a three-position hand would merge 146 and 149.
The observed transition is informative about funding, while
the count stays fixed across the short 262–263 interval.

The price is for 75 to pay 54. The other route matters.
Withhold z from 16 and keep m fixed. In ten matched pairs
the entire record through the question at 16 agrees and
the next payer differs. No prediction from that prefix can
pick the right payer on both copies. For one source, pooling all 18
settings at 25 Early gives two possible histories through 247.
After 133 the next payer is 7 in four settings and 33 in eight.
After 134 the counts are one and five. Supply the funding choices
to obtain the forecast above. These are counts of settings, with
no probability distribution assumed.

[The next report at 7](transfer/OTHER_PATH.md) separates the two
single payers at tick 265 if the subsequent supply is controlled.
A further payment can hide the difference. Registering 176 on
fresh copies distinguishes the two tested histories even then.

## When does 75 hear the answer?

We [reserved a further return](RETURN.md) at 25 and 26 units.
Delay the remaining grants through the next intake at 75.
Start at its issue through the door to 48 at credit t. Its
mark is delivered to 16 via 29. After that receipt, 16 pays
29 with its then current count. The reply via 29 and 48
reaches 75 on the **first** receipt of the held intake.
The first report confirms how many credits 16 had at issue.
On Early it distinguishes whether 33 had paid before then.

| Ticks elapsed at 75 | Returned 247 | Returned 248 |
|---|---:|---:|
| 5 | 10 | 6 |
| 6 | 72 | 56 |

All 144 reserved pairs of arrival tick and report agree. The two
sources repeat the same 72 settings.
If s = m = 0 there are four intervening receipts, otherwise
five. The matching uses the directed issue and receipt
ordinals. The count from 16 on the previous intake at 75
was 244 Late or 245 Early. The return is distinguishable
from that older reading.

A simpler decoder found **after** this comparison needs only
two local payer identities at 75. If 48 pays at tick 133,
expect tick 140. Otherwise expect 138 if 54 pays at 136,
139 if another neighbour does. In 16 matched pairs with
m = 0 and s either 0 or 1, the records through 135 and the
issues before 136 agree. The predicted ticks differ. The
next receipt is the first distinguishing event on this book.

## One additional payment makes two choices visible

Keep Early at 25 and set m = 1. Hide two independent choices,
s = 0 or 1 at 48, z = 0 or 1 at 81. Observer 75 has the
**same complete journal through tick 138** in all four cases.
Once 16 has received the report via 29, let the laboratory
pay one unit to a third neighbour of 75, observer 104. Hold
any remaining grants until the return. Now read just the
60th payment from 48 through its door 1 at 75.

| Earlier grant to 48 | Earlier grant to 81 | Tick at 75 | Report from 16 |
|---:|---:|---:|---:|
| 0 | 0 | 139 | 247 |
| 0 | 1 | 139 | 248 |
| 1 | 0 | 140 | 247 |
| 1 | 1 | 140 | 248 |

Observer 75 can read **both choices** from one answer.
The first changes when the answer arrives on 75's credit
clock. The second changes the count it carries from 16.
The [intervention plan](SIDE.md) forecast the two changes.
The joint decoder follows from their combination.

Why does one unit work? Observer 104 pays doors 2, 0, 1,
reaching 75 last. It has two units if s = 0 and three if
s = 1. The extra unit lets it reach 75 in the second case.
That payment carries 245 and advances 75's clock before the
answer. With zero extra units neither case gets this receipt.
With two both do. For either control the whole record at 75
through the answer agrees across s at fixed z. Only the
middle price separates all four cases among these three bids.

Across all [48 comparisons](side.json.gz), including the
s = 2 and m = 0 controls, 20 acquire one more receipt. Each
keeps the same return contact, report and journal at 16 through
the tested send. Thus the extra tick measures a specific paid
event at the observer. Counting it as extra travel would need
independent evidence.

## Do the two travel times still fit?

At the original 48-unit setting [both timing proposals](../../issue_pair/reverse/ADJUST.md)
pass the [full order test](times.py), including the variation
of the two 16–7 arrivals by 1 − τ with τ = 1/1536. Each
fits **1,386,072** matched deliveries over the 36 settings
after counting duplicate sources once. At 262 the report reaching
7 from 16 gives 54's latest delivered receipt count. This records
the number of contributions in the tested settings. It gives no
duration between 7's receipts 262 and 263. This full order
test covers the 48-unit setting only.

There is a general reason for a local ambiguity. On finitely
many strictly dated books, delay each 16–7 receipt in both
directions by the same small positive amount, less than the
minimum slack to its next local entry. Extend both flight
prices by the same amount. All sends and other receipts keep
their dates. Every order and count survives, including choices
made from the same prefixes. This argument requires that no
extra interval condition pins a shifted arrival. A second
independent phase sample at that event could break it.
No autonomous phase or physical range is established here.
The final physical law remains open.

## Reproduce

Run `python3 -IBS read.py`, `python3 -IBS relay.py` and
`python3 -IBS test_local_price.py` here. Use `python3 -IBS times.py`
for the longer order comparison. For native replay, run
`python3 -IB acquire.py` and `python3 -IB echo.py` in the
settlement environment. Both reverse sender enumeration and
check the output against the saved archives.

* [First acquisition](acquire.py) and [records](books.json.gz).
  Each row stores incoming and outgoing operations since U52
  on ten books, four registered journal segments with digests
  of earlier entries, and the U52 counts, stock and ready doors.
  The 48-unit rows also store full comparison words. Separate
  16–75 and 54–7 registrations preserve the ordinary operations
  through clearance. No observer reads all four clocks.
* [Further intake](echo.py) and [records](echo.json.gz).
  The experiment retains the 16–75 registration. It checks
  the earlier records byte for byte before reading the next
  intake. The extension ends before further grants.
* [Third payer](side.py) and [reader](side_read.py). Run
  `python3 -IB side.py` to reproduce the intervention and
  `python3 -IBS side_read.py` for the comparisons. The original
  three registration settings and the later tests use ordinary
  service. The laboratory controls funding and stopping.
