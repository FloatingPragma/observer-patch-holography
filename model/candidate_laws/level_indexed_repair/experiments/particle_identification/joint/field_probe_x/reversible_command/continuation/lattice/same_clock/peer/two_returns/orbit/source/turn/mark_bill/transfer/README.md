# One report and one bit predict the next 96 turns

[Both report streams and both prices](BOTH.md) extend this result to the slower branch on the same releases.

[The two modular readings](FLIP.md) follow from the same forecast. Reading a later contact chosen by the first answer also reproduces the proposed 7/12 frequency.

**2a and 2b · Level-indexed repair v0.1.** At cut 32 H keeps the date and number of the last Y report. P supplies one earlier payment bit. Given the planned extra payments, this predicts **784 later reports**, including the round trip of each, and **1,168 purchase prices** at D. The test uses [existing records](../../books.json.gz) from two bounded Level 202 placements, with 16 active and 16 passive histories. The [first prediction](PLAN.md) failed during the drive. The successful calculation below was developed after seeing that control.

For example, P 662994, H 662999 and D 663006 compare the [FS and VS preparations](../../README.md). P pays three extra times after ordinary intakes 32, 44, …, 116.

| Reading | FS | VS |
|---|---:|---:|
| Last report at cut 32, H count and Y number | 29, 21 | 30, 22 |
| Did F pay P two ordinary turns before that report? | No | Yes |
| Next report, H count and Y number | 33, 24 | 35, 25 |
| Round trip in H's P receipts | 3 | 4 |
| Grants D needs for 360 issues at ordinary turn 51 | 95 | 96 |

## Transfer of the earlier price rule

P counts intakes from H, D counts complete triples and H counts receipts from P. P identifies the extra triples in its own book. Match each to H's corresponding receipt. Prices are taken before any extra issues at a cut. The [settlement replay](../../verify.py) checks this correspondence.

Apply the [earlier correction](../README.md) unchanged, using H's latest Y number, the age in ordinary turns and the earlier bit at P. Use the other two doors of D from the [free reference](../../../../../books.json.gz) for its external income. At cuts 24–32 and ordinary offsets 8–12 after each command, plus the matching passive windows, the correction predicts all **1,568 cumulative F deposits** and all **832 available bills**. Fixing the bit to zero misses 284 deposit counts.

On offsets 1–7 after each command it misses **48, 48, 40, 40, 32, 8, 0** counts out of 128 each. This includes 16 undefined readings at age four. A report arriving on the extra receipt belongs to the preceding ordinary index for this age calculation. There are 32 such reports. From ordinary index 20 through 128, successive reports have gaps of three, four or five ordinary turns in 80, 764 and 16 cases respectively.

## Follow the payments from cut 32

Freeze the report at cut 32. Call its date t and number m and the bit at t−2 b. Use no later answers. At t−2 F paid two doors including Y. The replay checks that F had no excess left and Y's next issue would return to F. These are conditions of this preparation.

* In F's cyclic order Y,D,P the two doors were P,Y if b is one or Y,D otherwise. D has received m−b payments from F.
* In order D,Y,P the pair was Y,P or D,Y respectively. D has received m.

Continue from the next door. F gets two inputs each ordinary turn, one more just after each extra triple and one whenever Y returns. Issue up to three, retaining any excess. Y returns next turn following the mth payment and every third payment to Y thereafter. This predicts D's cumulative count R. With E the external income through turn q, D's price is $40+3q-E-R$ because D starts with 321, keeps one and buys 360 issues on a disposable copy.

When Y returns on ordinary turn j, F pays all three doors and P carries the mark to H on its next issue to H. Write $A(j)$ for the number of extra triples strictly before j. H learns the number at count $j+1+A(j)$. The returning mark identifies H's outgoing record at count $j-2+A(j-2)$. The difference gives **704 trips of three and 80 of four**. These are contact counts at H.

Without resetting, the calculation gets every date and number right through ordinary turn 128, all **3,072** cumulative deposits at 33–128 and all **1,152 active and 16 passive bills** available there. Omitting the input from each extra triple misses 1,360 deposits and 1,024 bills. These checks overlap the first comparison. The schedule, door order, reference income and [purchase apparatus](../../yield_per_report/README.md) are supplied. The prediction concerns a driven payment cycle. It leaves proper duration, the split of travel and waiting, and physical energy open.

Run `python3 -IBS check.py` here. The [check](check.py) verifies all three archive digests, replays 618,808 delivered payments and checks the purchases including the [passive copies](../../yield_per_report/passive.json.gz).
