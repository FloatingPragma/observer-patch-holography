# Which clocks reveal the original deposit?

**2a and 2b · OW-26 · bounded Level 202.** Observers can now match the source and the blank at every working job **and** at the absolute receipt clocks of donor 2 and all three source neighbours. Beyond those four, there are six more observers at contact distance two. Of 64 ways to select their clocks, **27 still allow an exact match and 37 reveal the original funding**. This decides which comparisons force the three-grant work price under a common exterior standard.

[Signed records](clocks.json.gz) · [Grant prescriptions](turns.json) · [Reader and acquisition](clocks.py) · [Original price comparison](../README.md) · [Matching every clock modulo three](../phase/README.md)

[A repeated test](REPEAT.md) uses local returns at 2 to bound what extra price could come from memory. [Two terminal jobs](../phase/recoil/README.md) give an independent comparison for fresh grants at 2 and 48.

## Who can compare what?

Use the same primed donor and three vacant neighbours. In the paid trial give 2 a triple to pay the three neighbours once each. On the blank leave them vacant. Finish the common quiet preparation. Only the later purchases at contact depths six and seven count as exterior grants. Use all payments **including formation** for an observer's lifetime receipt count. A job at clearance specifies both its cost in further grants and its next recipient. The [blank survey](../../../retained_source/shell_balance/ADDRESS_PLAN.md) and the signed transfers identify these comparisons. No conversion from receipts to elapsed time enters.

| Central recipient | Other two payers besides 2 |
|---|---|
| 7 | 0, 4 |
| 25 | 12, 30 |
| …788037 | …788038, …788060 |

Take as given all next jobs, the four absolute clocks at 2 and its neighbours, and any fixed subset of the six clocks in the right column. One can also include all 47 interior receipt counts modulo three. The question concerns that list of readings. An observer keeping its full signed journal has more information.

## Eight exterior purchases

Each row names three extra clocks held equal. Read the last six digits for long addresses. Give the positive and negative parts of the [turn balance](../README.md#how-to-construct-the-comparison) to the two arms. Here the turns include the donor's three issues. Thus the starting grant difference to subtract is three at 2. The list order is the same 47 interior and 21 rim homes. Inspect the signed books for legality. The equations alone would not establish it.

| Equal extra clocks | Exterior grants, paid / blank | Payments after formation, paid / blank | Payments after one further grant at 2, either |
|---|---:|---:|---:|
| 0, 12, …788038 | 129 / 132 | 2,577 / 2,739 | 148 |
| 0, 12, …788060 | 236 / 239 | 6,528 / 6,528 | 36 |
| 0, 30, …788038 | 128 / 131 | 2,563 / 2,725 | 44 |
| 0, 30, …788060 | 251 / 254 | 9,145 / 9,319 | 88 |
| 4, 12, …788038 | 253 / 256 | 9,248 / 9,464 | 28 |
| 4, 12, …788060 | 153 / 156 | 3,474 / 3,702 | 97 |
| 4, 30, …788038 | 153 / 156 | 2,852 / 3,050 | 47 |
| 4, 30, …788060 | 147 / 150 | 2,583 / 2,781 | 68 |

The two arms within each row finish with identical next jobs. The fresh grant then produces the same signed entries at every home. Each omitted second neighbour has received three fewer payments on the source trial. For example, in the second row 2 has received 51 payments in each trial. Observers 8 and 10 also agree in this row. The purchases were chosen by solving for integer turns. The counts and the choices of which clocks would agree were tested on the ordinary service. The reader checks both traversals on widths 22 and 26. No payment enters a collector. The bills need not be minimal.

## Why there must be three disagreements

Write $C_v$ and $I_v$ for receipts and issues since priming, and $s_v$ for two minus the grants needed for the next job. Use paid minus blank differences. At equal next jobs, every issue difference is a multiple of three. The difference at 2 is exactly three because the receipt count there agrees and 2 alone got three extra grants inside. Each neighbour therefore gets one extra payment from 2. To keep its clock equal, the contributions of its two other payers must sum to one less. Each of those payers has equal final holdings and no independent grant. Its issue difference equals its receipt difference. Thus for each pair $i,j$,

$$
 \Delta C_i + \Delta C_j = -3 .
$$

At least one member of each pair must disagree. The table attains exactly three disagreements and every possible placement of them. The subsets that can be matched allow neither, the first or the second payer in each pair, hence $3^3=27$. This includes the empty subset.

## What a complete pair buys

On any one of the other 37 choices a complete pair can do more than detect a mismatch. It can recover 2's net funding. For a given neighbour $h$ with other payers $i,j$, infer each of their issue counts as $s_v^{\rm start}+C_v-s_v$. Divide it by three. Each complete turn contributes one payment to $h$, and the remaining first one or two doors are known from the starting survey. Subtract both contributions from $C_h$ to find how many payments 2 made to $h$. The next door at 2 fixes its incomplete turn. Subtract its contribution and multiply the remaining count by three, then add the incomplete turn length. This yields $I_2$. The reader verifies all three reconstructions in all sixteen trials.

Consequently $s_2-s_2^{\rm start}+I_2-C_2$ is available from these clocks and jobs. It is zero on the blank and three on the source. It is conserved through every ordinary payment and exterior grant. The argument uses the fixed preparation with no additional funding of either second neighbour. For other funding protocols their grants would have to enter the calculation.

## What is priced

Suppose the measured total work at the two endpoints is determined by the indicated jobs and selected clocks. Allow an arbitrary joint function of them. Suppose also that ordinary transfers conserve this work and the exterior grants each add the same $E$. For any of the 27 choices a row matches the entire list, hence the source's original work exceeds the blank's by **exactly $3E$**. The endpoint assumption need only hold on that matched comparison.

For the other 37 choices, add any coefficient times the reconstructed net funding at 2 to such a price. Every exterior increment and ordinary balance survives. The inferred source excess changes by three times the coefficient. Thus the same exterior standards alone cannot pin down that excess on the larger class of readings. Even where the price is forced on a smaller list, an independent energy calibration must justify using that list for the gravitational source. The [stress and field corrections](../../../../BALANCES.md) remain separate.

Run `python3 -IBS clocks.py` here. With the reference environment, `python3 -IB clocks.py --acquire` repeats both widths and traversal orders.
