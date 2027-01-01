# Three identical payment words and an order that reverses

**2b · Level-indexed repair v0.1 · bounded Level 202, seed 1477.**
After 12 [weighs the moving surplus at 25](../README.md), buy one
free probe at 7 or at 52 on separate continuations. Observers 14,
31 and 46 each write the same complete local payment word on both
probes. Still, **46 receives its third payment before 14 receives
its fourth on the probe from 7, and after it on the probe from 52**.
The two orders require different clock conversions or a change
in the difference between outward and return flight times.

The [reports carried on these payments](STAMPS.md) already differ
at the first receipt. The exclusion below concerns conversions
based on the compact payment words. A reader retaining the reports
has more information. [What 31 learns from one receipt](TRANSFER.md)
checks 168 buyers with that extra information.

## Which events match?

Use the [signed books](../books.json.gz), cut at25, arm original.
Both continuations start after the same weighing and source
journey. Only the buyer admits a fresh unit. The probe follows the
ordinary payments until it stops at 327. Match each issue to its
receipt on the other book by directed contact and ordinal. Each
subsequent payment is the only onward transfer of the free surplus.
This fixes the order even though the three local words alone leave
it open. The comparison is retrospective.

| Observer | Complete new payment word in hex on both probes | Receipt positions from 7 | Receipt positions from 52 |
|---|---|---|---|
| 14 | 040103020500040103020500 | 17, 19, 37, **191**, 193, 217 | 12, 14, 32, **94**, 188, 212 |
| 31 | 030104020500030104020500 | 20, 22, 36, 194, 196, 216 | 15, 17, 31, 189, 191, 211 |
| 46 | 0401050203000401 | 21, 135, **139**, 195 | 16, 142, **146**, 190 |

The positions count transfers from the buyer. They locate the events
and assign no elapsed time. Number receipts $R_j$ and issues $I_j$
on each home separately, beginning at one on the probe. At these
three homes each receipt is followed by one issue. All the entries
before the probe agree between its two copies. The hex words cover
the probe only. No claim of equality includes later reports acquired
by comparing the books.

## What a reciprocal interpretation predicts

Test any translations of the local clocks to comparable additive
durations preserving the order of the payments. Let $G$ be the
translated date of 14's fourth receipt minus that of 46's third.
The table gives $G_7>0>G_{52}$. Define two combinations of intervals.
Each parenthesis uses **one observer's own clock**.

$$
\begin{aligned}
A&=(R_4-I_2)_{14}-(R_3-R_1)_{46}-(I_1-R_1)_{31},\\
B&=(I_4-R_3)_{46}+(I_6-R_5)_{31}-(R_6-R_4)_{14}.
\end{aligned}
$$

* $F$ sums the flights from 14's second issue to 31's first receipt
  and from 31's first issue to 46's first receipt.
* $D$ sums the flights from 46's fourth issue to 31's fifth receipt
  and from 31's sixth issue to 14's sixth receipt. The long excursion
  between the two flights is counted in 31's interval in $B$.

Subtracting the issue dates from the matched receipt dates gives

$$
G=A-F=B+D,\qquad 2G=A+B+D-F.
$$

The reciprocity hypothesis here means **equal sums $D=F$ on these
four tickets within each probe**. Their common value can change
between probes. Under that hypothesis, if each observer assigns
the same converted intervals to its identical local word, the order
on 7 predicts the same order on 52. It fails. In fact, equality of
$A+B$ and an unchanged $D-F$ already suffice for the contradiction.
Clock origins, the handling convention at other sites and the
durations of unrelated flights play no role.

If the proposed comparison gives each flight duration at least
$f>0$, the two opposite spans each contain 52 flights. Write
$\Delta$ for the value from 7 minus the value from 52. Then

$$
 \Delta(A+B)+\Delta(D-F)=2\Delta G\ge208 f .
$$

This bound can test tolerances on both quantities together. With
equal $A$ and equal $B$, $F_{52}-F_7=D_7-D_{52}=\Delta G\ge104 f$.
The sign test needs no positive numerical floor.

## Two accounts that still fit

The [integer replay](check.py) constructs both controls on the full
probe paths. The dates witness compatibility with the order.

1. Give each flight and each turn duration one. This gives $F=D=2$
   on both paths. The pairs $(A,B)$ are $(106,102)$ and $(-102,-106)$.
   Equal local words now have different elapsed intervals.
2. Preserve all local intervals within the probe at **every one of
   the 64 nonbuyer homes with equal complete nonempty probe words**.
   Allow different flight times. The replay first gives each such
   home a fixed offset between the two trials. It solves the two
   lists of order inequalities with these offsets and inserts the
   remaining events. Multiply receipt dates by any integer $n\ge2$
   and place each issue one unit after its receipt. Each flight lasts
   at least $n-1$. The opposite gaps are $52n$ and $-52n$. Thus
   $104$ is sharp as a limiting factor for the required change of
   either flight sum relative to that floor.

The same comparison occurs in eight pairs of existing continuations.
They reuse the two probe histories. Withdrawing the moving unit
at 12 or 25 removes the third receipt at 46. Withdrawal at rest
leaves both probe paths unchanged. A source-dependent gravitational
delay would require an independently identified signal and a
physical clock comparison on matched paths. This test distinguishes
timing assumptions at fixed source. The physical interpretation remains open.

Run **python3 -IBS check.py** here. It checks the parent weighing
and both purchases, follows every signed transfer and verifies both
date constructions with integers.
