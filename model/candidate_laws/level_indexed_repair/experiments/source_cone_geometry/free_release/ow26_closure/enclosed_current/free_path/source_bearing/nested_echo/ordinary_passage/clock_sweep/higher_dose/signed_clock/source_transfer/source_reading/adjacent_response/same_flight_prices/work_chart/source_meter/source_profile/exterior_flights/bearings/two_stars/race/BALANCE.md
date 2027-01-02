# A necessary reading at 52 even with arbitrary local memory

**2a and 2b · OPH-09, OW-26 and OW-27.** On [three grants](TURNS.md), repeatable directed travel and handling based on each site's entire ordinary signed history require a **strictly positive** timing difference at 52 if two other observers' interval ratios transfer. The receipt clock gives zero. One can test this incompatibility entirely in ratios on individual clocks. Its interpretation as a constraint on physical travel depends on how well those clocks resolve the intervals.

[Exact replay](balance.py) · [Registered controls](partners.json.gz) · [First return through 16](RADAR.md)

## Four readings on 52's own book

Use level-indexed repair v0.1, bounded Level 202, seed 1477, opening A. Check C separately. Each launcher $u$ buys one unit on a fresh copy. The first issue by 52 during this probe goes to 35. Its next receipt comes from 35. Call that receipt $F$. Use the time between that first issue and $F$ as the reference $P_u$.

* On launches 52 and 81, let $A_u$ run from $F$ to the next receipt, from 33.
* On launches 52 and 33, let $B_u$ run from the receipt immediately following $F$, from 33, through 52's final issue to 35. This includes a receipt from 79 and the handling after it.

| Launcher | Credit at first issue | Credit at $F$ | Receipt ending $A$ or starting $B$ | Credit at final issue for $B$ |
|---|---:|---:|---:|---:|
| 52 | 34 | 35 | 36 | 37 |
| 81 | 35 | 36 | 37 | — |
| 33 | 35 | 36 | 37 | 38 |

The target is a comparison of local ratios

$$
 K=\frac{A_{52}+B_{52}}{P_{52}}-\frac{A_{81}}{P_{81}}-\frac{B_{33}}{P_{33}} .
$$

Every run may use its own origin and scale. Receipt counts give $K=2-1-1=0$. Counting all signed entries also gives zero, with two entries in each $A$, three in each $B$ and one in each $P$. Neither method measures a fractional issue time within a receipt gap. In particular the passive reports supply no such timing.

## A finite implication with no bound on the length of the ordinary history

Give the $n$th ticket from $a$ to $b$ a positive duration that repeats across the three launches. Even tickets on the same directed contact may take different times at different ordinals. Each handling time may be any nonnegative function of incoming contact, reader, outgoing contact and the complete earlier local signed word, including whether that reader funded this grant. The word identifies the local ordinal. Fix the rule on one opening. It uses no foreign reports or external launch label. The calculation prices only the chain of this one grant.

Use $X_u,Y_u,D_X,D_Y$ as in [the two local ratios](TURNS.md). Suppose $X/D_X$ transfers at 16 between launches 81 and 33 and $Y/D_Y$ transfers at 83 between launches 33 and 52. The replay checks the following identities coefficient by coefficient for the full words.

1. All prices in each of the two reference intervals $D_X,D_Y$ repeat across its two launches. Hence $X_{81}=X_{33}$ and $Y_{33}=Y_{52}$ in the additive account.
2. All three $P_u$ have the same 24 directed tickets, starting with the twelfth from 52 to 35, and 23 internal turns with identical earlier words. Write their common price as $P$. Within each of the pairs for $A$ and $B$, the flights and every handling charge outside 52 cancel in the difference. This leaves only one pair of waits for $A$ and two for $B$.
3. The signed sum
$$
 (X_{81}-X_{33})+(Y_{33}-Y_{52})+
 (A_{52}-A_{81})+(B_{52}-B_{33})
$$
has **only positive remaining coefficients**. It contains 12 flights and 12 turns including the complete bill for $D_X$. Removing that bill still leaves ten flights and ten turns.

Thus $PK>D_X>0$. Knowing that the two ratios transfer suffices for the sign. Their numerical values never enter this argument. The prediction uses no comparison of uncalibrated dates between observers.

## Which earlier reading could matter?

If waiting at 52 depends only on the directed turn and the preceding **three signed entries**, without the funding marker, the two $B$ bills agree. Then $A_{52}/P_{52}>A_{81}/P_{81}$ is necessary. Both numerators use only receipt endpoints.

If only the **last two** entries are available, the entire discrepancy must be on the turn from 35 toward 33. Before the receipt from 35, 52 had issued to 79 and then 35 on its own launch. On the 81 launch it had received from 79 and then issued to 35. The wait after two issues must exceed the other wait by more than $D_X$. A single previous entry cannot distinguish them. A binary distinction read from the last two entries suffices for the [explicit constant-flight example](TURNS.md). That example gives $P=47$, $A_{52}=48$, $A_{81}=4$ and both $B$ values 33, hence $K=44/47$.

This example matches the two ratios at 16 and 83 and all repeated ordinary issue-to-return intervals in the earlier test. It disagrees with the additional receipt-clock comparison at 52. An independent calibration that confines the two issue endpoints in $P$ and $B$ would make the test quantitative for elapsed time. Arbitrary report-dependent waits, unequal travel and a different calibration of those clocks remain possible. The result does not identify a gravitational cause.

Run `python3 -IBS balance.py`. The replay uses the original grants and the complete signed prefixes. It introduces no additional exposure.
