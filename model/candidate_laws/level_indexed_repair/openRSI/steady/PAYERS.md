# When will the next receipt contradict a clock fit?

**2b · OW-27 calibration.** At observer 90 the first fifteen receipts of a selected interval admit periodic registrations and predict **63 next** under that hypothesis. The book gives **125**. Even after the next two receipts each pair still admits its own exactly periodic fit. A second example at 27 on a complete small sphere requires over 19% variation in intervals of at least one payer. If the dispatches are steady in 27's units, the delay from dispatch to registration must vary by more than 9% of one payer's period. Both examples were identified retrospectively.

[Replay](payers.py) · [Theory of steady pairs](README.md) · [A different test on three stations](../clock/returns/THREE_RATES.md)

## What the receiver can check

Read the payer at each successive registration in one book. A letter denotes one payer. Date each registration on a proposed strictly increasing local clock. The **spread** K is the largest, over payers, of the longest interval divided by the shortest interval between successive registrations from that same payer in the window. Origins, rates and units are free. A pair fit uses just the two corresponding streams, keeping their order. All times below are witnesses in arbitrary units. The book itself gives order.

This allows a test even if no duration has been calibrated. A new time assignment respecting the record must obey the same bounds. Physical arrivals could coincide before registration. A regular emitter could have changing propagation times or changing registration delays. The bounds apply to the stated readings and do not identify the cause.

## A wrong next-payer prediction at 90

Use bounded Level 202, seed 1477, q97, [moved purchase](../../experiments/tidal_shape/loops/HIDDEN.md#what-was-withheld), arm B `4,1,1,0,0`. At the cut on 18's receipt 57 move one unit from 46 to 14 in the 84-unit purchase. Take 90's absolute receipts 17–33. With A = 123, B = 63, C = 125 the word is

`ABBABCABABACBBA` **`CB`**.

Both priorities at 27 give the same result. The 17 registrations at 90 occupy entries 7, 9, …, 39 after the cut, each between two issues. Their order needs no tie breaking between simultaneous inputs at 90.

A schedule below gives a first date and a period, starting the count for each payer at zero.

| Registrations fitted | A | B | C |
|---|---|---|---|
| All three, first 15 | 0, 28 | 4, 22 | 52, 61 |
| A and B, full 17 | 0, 14 | 2, 11 | |
| A and C, full 17 | 0, 3 | | 4, 9 |
| B and C, full 17 | | 0, 6 | 13, 14 |

**Prediction using only the first fifteen.** Assume the three streams continue periodically with no missing registrations. Number each payer's events from one. Write a, b, c for the periods. The first and sixth A enclose seven B, so $6b<5a$. The first two C enclose three A, so $c>2a$. The next B must occur before the next A since $B_7<A_6$ and $b<a$. It also precedes the next C since
$$
 B_8<A_6+b=A_5+a+b<C_2+c=C_3.
$$
The observed $C_3<B_8$ rules out all such joint schedules. The first row fits even the first sixteen as a finite list if one allows the B stream to stop.

**How far off?** Now write a, b, c for the shortest gaps in this window. Use positions in the full word, numbered from one. The C interval 6–12 contains two A gaps. The C interval 12–16 is covered by the overlapping A interval 11–15 and B interval 14–17. The six B gaps from 2 to 14 are covered by A from 1 to 7, C from 6 to 12 and A from 11 to 15. Hence
$$
 2a<Kc,\qquad c<K(a+b),\qquad 6b<K(3a+c).
$$
Eliminating b gives $(6-K^2)c<(6K+3K^2)a$. Thus $3K^3+8K^2>12$, directly if $K^2\ge6$. The infimum u is the positive root at equality, between 1.03896 and 1.03897. To attain the limit set $b=2/u^2-1$, $c=2/u$ and use
$$
 A=(0,u,2u,2u+1,2u+2,3u+2),\quad B=(0,b,2b,3b,4b,5b,6b,6b+ub),\quad C=(2u,2u+2,2u+2+c).
$$
Here $6b=3u+2$ and $c=u(1+b)$. Break ties by adding a vanishing positive multiple of each position.

**Control.** With arm A `3,3,0,0,0` and the same moved purchase, 90's window swaps just the first two letters. Dates $A_j=j$, $B_j=j-1$, $C_j=2+2j$ for zero-based j respect this order allowing ties. The same perturbation gives spread arbitrarily close to one. Every proper contiguous subwindow of the original word therefore has infimum one, by this control if the first event is dropped or the first row of the table if the last is dropped.

## Ten receipts on the complete sphere

Use level-indexed repair v0.1, Level 0, seed 5007, placement 1, initial stock 4. Settle, give one unit at 25, then one at 8. Run the [162 grants at 0](../../openwave/anchor_test/full_opening/SCAN.md), clearing after each grant throughout. Use no subsequent bid. The [archived scan](../../openwave/anchor_test/full_opening/scan.json.gz) has both priorities. Its [acquisition](../../openwave/anchor_test/full_opening/scan_native.py) compares both traversals. The replay reconstructs all signed books of these programs from the settled opening and cyclic doors.

Observer 27 begins the scan at receipt 78. Its scan receipts **86–95**, absolute 164–173, come from A = 16, B = 24, C = 36 in this order.

| Position | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 |
|---|---|---|---|---|---|---|---|---|---|---|
| Payer | A | C | B | A | C | A | A | B | B | C |
| Grant number | 110 | 110 | 114 | 114 | 115 | 116 | 118 | 119 | 119 | 122 |

The grants locate the records. Their numbers supply no durations. One surplus is moving at a time. The result persists under both priorities.

| Pair | A | B | C |
|---|---|---|---|
| AB | 0, 2 | 1, 6 | |
| AC | 0, 4 | | 1, 6 |
| BC | | 5, 4 | 0, 7 |

**Joint bound.** Use one-based indices within each payer's list and write $A_{ij}=A_j-A_i$ and similarly for B and C. Three strictly positive margins are
$$
 X=C_{23}-A_{34}-B_{23},\quad
 Y=A_{12}+B_{12}-C_{12}-A_{34},\quad A_{13}-C_{12}.
$$
The first follows by nesting two disjoint intervals. For the second, the overlapping intervals from $A_1$ to $A_2$ and $B_1$ to $B_2$ cover $C_{12}$ and $A_{34}$. With shortest gaps a, b, c this gives
$$
 Kc>a+b,\qquad (K-1)a+Kb>c,\qquad 2Ka>c .
$$
Therefore $b<(2K^2-1)a$ and $(K^2-1)b>(1+K-K^2)a$. Combining and dividing by K gives $2K^3-2K-1>0$. The infimum k lies between 1.19148788 and 1.19148789. At the positive root use
$$
 A=(0,k,2k,2k+1),\quad B=(k,2k+1,2k+2k^2),\quad C=(0,2k,2k+2k^2).
$$
The two B intervals have ratio $(k+1)/(2k^2-1)=k$. Again perturb ties.

**A prediction for one payer.** If B and C are both regular, $X+Y>0$ forces $A_{12}>2A_{34}$. The factor two is sharp. Take $A=(0,2,7/2,9/2)$, $B=(2,9/2,7)$ and $C=(0,7/2,7)$. Mix in a vanishing fraction of the strict dates $A=(-1,6,15/2,8)$, $B=(5,9,13)$ and $C=(0,7,14)$. Both B and C stay periodic.

**Control at equal counts.** Replace the preparation at 8 by another at 25. Both preparation grants still leave 27 at receipt 78 and the scan still adds 126 receipts. The ten letters become `CABACAABBC`. One exact common fit gives A, B and C first dates and periods $(11,2),(12,7),(0,14)$ respectively. The earlier histories differ.

## What would steady dispatches require?

For the ten-letter comparison, suppose each payer's dispatches translated into 27's units have a constant period, now denoted a, b, c. Match every registration to the corresponding dispatch without omissions or overtaking within a stream. Let $J_A,J_B,J_C$ be the ranges of the total delays within each stream, including registration, and $\gamma>0$ the smallest adjacent separation among the ten registrations. No equal mean delays are required.

Expanding X and Y above gives three and four adjacent separations respectively, counted with multiplicity. Thus
$$
 7\gamma\le X+Y=A_{12}-2A_{34}+B_{12}-B_{23}+C_{23}-C_{12}
 \le -a+3J_A+2J_B+2J_C.
$$
At least one delay range is **at least $a/7+\gamma$**. Equality occurs for $a=7,b=12,c=16$ with $A=(0,9,16,21), B=(8,22,32), C=(1,15,33)$. For sharpness as $\gamma$ tends to zero, keep the periods, replace 9 and 16 in A by $8+\gamma,15+\gamma$, 22 in B by $21+\gamma$, and C by $(\gamma,15,32+\gamma)$. For $0<\gamma\le1$ all ranges are $1+\gamma$. Move the dispatch origins earlier to make all delays positive.

**No rate scale needed.** Put $r=\max(J_A/a,J_B/b,J_C/c)$. Then
$$
 a(r^3+r^2+11r-1)\ \ge\ \gamma(7+r^2) \qquad(0\le r<1).
$$
Indeed $(1-r)c\le(2+r)a-2\gamma$ from the third margin. X gives $(1-r)(a+b)\le(1+r)c-3\gamma$, so $b+c\le(2c-3\gamma)/(1-r)-a$. Substitute these bounds in $7\gamma\le(-1+3r)a+2r(b+c)$.

In particular r must exceed the positive root of $r^3+r^2+11r=1$, between 0.09010 and 0.09011. This also holds trivially for $r\ge1$. The infimum for this local order is sharp. Take r just above the root and set
$$
 a=1,\quad \gamma=\frac{r^3+r^2+11r-1}{7+r^2},\quad
 c=\frac{2+r-2\gamma}{1-r},\quad b=\frac{2-r+2\gamma}{1+r}.
$$
Use
$$
 A=(0,1+r,2+r,3),\quad B=(1+r-\gamma,3+\gamma,2c),\quad C=(\gamma,2+r-\gamma,2c+\gamma).
$$
The five close pairs have separation $\gamma$ and the other separations stay positive at the root. Subtracting the arithmetic progressions gives ranges $r,rb,rc$ since $2c=1+r-\gamma+2b$. This sharpness is for the local timing constraints. Additional transit tests may exclude these schedules.

## Where two payers already suffice

On all 384 [three-probe settings](../clock/returns/THREE_RATES.md) at opening 1486, compute the [two-letter products](PROOFS.md) on complete payer lists. Each product is a lower bound on squared spread by multiplying the two interval cover inequalities. At 8 the minima for pairs (3,19) and (19,21) are $63/32$ and $21/16$. At 23 those for (10,40) and (38,40) are $63/40$ and $21/16$. The other pair at each receiver has product at most one. Here use the order **as registered**, including the supplied priority within an intake. These tests require no assignment of a common clock to different receivers.

Run `python3 -IBS payers.py` for the signed replays, the projected calendars, controls, finite brackets and delay examples. No part of these records alone assigns physical seconds, a gravitational shift or a travel time to a payer.
