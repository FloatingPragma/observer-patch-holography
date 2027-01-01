# Three observers put bounds on each other’s clocks

**2a and 2b · level-indexed repair v0.1 · bounded Level 202 · q97 · seed 1477.** Two observers can give strictly regular dates to selected pulses on all 2,343 purchases with the same relative period and offset. Add a third observer and some dates must move. The smallest possible maximum displacement has infimum **1/26 of one reference period**. With 24 more heavily funded purchases included it rises to **13/50**. Both bounds follow from recorded causal order alone.

[Preparation](../returns/peer/MENU.md) · [Return comparison](../returns/peer/relay/README.md) · [Pulse records](pulses.json.gz) · [Exact check](check.py) · [Reconstruction](rebuild.py)

[Later payments separate dispatch from waiting](DISPATCH.md) under a clock calibration tested on 3,257 settings.

## Which pulses?

Use the cut at 18’s credit 57 and the ordinary receiving priorities. Keep every receipt but mark three recurring signals. Each reader numbers its own marked receipts from 1 after the cut.

| Pulse | Reader | Who paid it? |
|---|---:|---:|
| $A$ | 131 | 170 |
| $B$ | 170 | 135 |
| $C$ | 135 | 170 |

The letters label clocks here. The three opening preparations also have historical names A, B and C. No opening label enters a clock. Separate registrations pair 170 with 131 and with 135. We check identical signed histories on the matching purchases. The comparisons of 131 with 135 use the whole network’s payment ancestry.

For a local pulse record the last remote pulse known at that receipt and the first remote pulse that hears of it. These give strict lower and upper bounds on any comparable date. An absent report gives no bound on that side. The second comparison can be made only after the reply. We use no shared time zero, service period, midpoint convention or law for signal delays in the following test.

## Two clocks

Express dates in B periods, writing $B_j=j$ and $A_i=b+(i-1)s$ with $s>0$. This is a choice of units and one free offset. For every record ask whether $L_i<A_i<U_i$ for its two bounds. For all 2,343 purchases together the **exact** range is

$$
8/7<s<6/5.
$$

Indeed $B_{15}\prec A_{12}$ and $A_5\prec B_7$ require $7s>8$. Also $B_2\prec A_1$ and $A_{11}\prec B_{14}$ require $10s<12$. For sufficiency eliminate $b$ by comparing each lower bound $L_i-(i-1)s$ with every upper bound $U_j-(j-1)s$. The [replay](check.py) finds no stronger constraint, even with a common offset. It finds this same interval on each menu separately.

The two-buyer books were used to select the clocks. We then tested the interval on three and four buyers. Here is how many purchases even admit a fit when each may choose **its own** slope and offset. Keep the B pulse fixed and change the receipt stream used at 131.

| Extra buyers | Purchases | All receipts | From 96 | From 168 | From 170 |
|---|---:|---:|---:|---:|---:|
| 2 | 198 | 2 | 32 | 14 | 198 |
| 3 | 660 | 14 | 162 | 80 | 660 |
| 4 | 1,485 | 65 | 419 | 249 | 1,485 |

These are possible regular descriptions of selected records. They do not prove an autonomous oscillator, identify a modular generator for the selected subsequence or turn every receipt into an equal duration.

### A forecast beyond the original trains

Every common fit places $A_{15}$ strictly between $B_{18}$ and $B_{19}$ and $A_{16}$ between $B_{19}$ and $B_{20}$. Use $A_{12}>15$ and $A_{11}<14$ with the slope bounds. This predicts limits on what can already have been heard at either end. It does not require that either message arrive immediately.

We froze those limits and gave all twelve buyers another 1, 2, 3, 4, 5, 7, 10 or 14 units each, separately on each opening. All 24 trials had both A pulses. The latest B pulses heard were **18 and 19** respectively throughout. The first B pulse hearing of $A_{15}$ was 19 or 20. For $A_{16}$ it was 20 in 21 trials. The other three had no twentieth B pulse.

**The full trains failed to transfer.** Only the three one-extra trials and opening B with two extra per buyer admit any affine pair, even allowing fresh rates and offsets. For example on opening A with two extra each, $A_3<B_5$, $B_{13}<A_{10}$ and $A_{18}<B_{22}$ require both $7s>8$ and $8s<9$. The successful checks on two pulses alone would have missed this conflict.

## Three clocks

Allow each pulse to move by at most $\epsilon$ B periods either way about a regular train. Keep the nominal periods and offsets fixed across preparations. A shift may vary with the pulse and purchase. Give C its own slope $v$ and offset. Three observed comparisons already require a positive allowance.

| Purchases included | Earlier | Middle | Later | Sharp infimum of $\epsilon$ |
|---|---|---|---|---:|
| Original 2,343 | $C_2\prec B_3$ | $B_{17}\prec C_{14}$ | $C_{15}\prec B_{18}$ | $1/26$ |
| Also the 24 extensions | $C_2\prec B_3$ | $B_{41}\prec C_{35}$ | $C_{52}\prec B_{59}$ | $13/50$ |

Twelve individual four-buyer trials contain the entire first certificate. All three extensions with fourteen extra per buyer contain the second. The lower bounds hold even on those individual trials. For the first, subtract nominal dates to get $12v>14-4\epsilon$ and $v<1+4\epsilon$. For the second, $33v>38-4\epsilon$ and $17v<18+4\epsilon$. Eliminating $v$ gives the strict thresholds in the table.

**Sharpness.** Take these nominal dates with $B_j=j$. The last column gives the greatest nominal date of a predecessor minus that of its successor among comparable pulses. It is computed separately for each pair of readers.

| Domain | $A_i$ | $C_i$ | A/B, A/C, B/C |
|---|---|---|---|
| Original | $(29+15(i-1))/13$ | $(25+15(i-1))/13$ | $1/13,-4/13,1/13$ |
| Extended | $(75+28(i-1))/25$ | $(60+28(i-1))/25$ | $13/25,-13/25,13/25$ |

For any allowance above half the greatest excess, every predecessor's lower endpoint lies strictly below its successor's upper endpoint. The comparisons include transitive pairs. In each finite order, assign each pulse the maximum lower endpoint among itself and its predecessors, then add a sufficiently small positive multiple of its rank in a topological ordering to make the inequalities strict. Unmarked entries can be inserted between their dated predecessors and successors by the same argument with wide intervals. This proves existence for the full records. The ordering in the proof carries no elapsed time.

## What actually changes between two signals?

On all 2,343 purchases the first service after $B_2,B_3,B_8$ pays 131 at $A_1,A_2,A_6$ respectively. All six receipts end their intakes. Under the exact two-clock fit the delay from $B_3$ to $A_2$ exceeds that from $B_8$ to $A_6$ by $5-4s$, strictly between **1/5 and 3/7** of a B period. Thus the clock and repeated-delay hypotheses make different predictions. The delays include waiting to issue the payment.

**Two realizations with identical pulses.** On the original domain keep A and B exactly regular, with $A_i=(61+30(i-1))/26$. Use the first C train in the table and allow only C to move, by at most $1/12$. The three greatest excesses become $-1/26,-11/26,1/13$, so these intervals work by the same argument. No other selected pulse can lie inside the three payment intervals. Their lengths are $9/26,13/26,3/26$. The closest C pulses on the earlier side precede the respective B receipts by the recorded order, and even the earliest allowed next C pulse is later than the A receipt.

Each actual issue lies strictly between its two pulses. It can be placed anywhere in that open interval before extending dates to the other entries. Every pulse ancestor of the issue is at or before the starting pulse and every pulse descendant at or after the ending pulse. The three intervals are disjoint and ordered. Place each issue $1/26$ before reception to get equal flights. Place it $1/26$ after its starting pulse to get equal waits. This preserves all three clocks. An independent comparison of the two handling waits would tell how much of the shortening belongs to flight. These three payments alone establish no gravitational delay.

## A separate radar check

At 131’s lifetime credit $i$ use the latest **credit** heard from 170 and the first credit at 170 that hears $i$. Count the B pulses through each of those credits. Add the counts to date $i$ in half-periods by the radar midpoint convention. The two counts at 24, 28 and 29 are always $(0,0),(2,2),(2,3)$, giving intervals **4 and 1**. On C/29-71 and C/0-12 we checked each reader other than 131 with both reports available at all three stops. Among clocks counting payments from one fixed neighbour, only 170 counting 135 passes the positive four-to-one test on both purchases. This search used reconstructed reports, including those outside the native pair menu.

For the [two returns](../returns/peer/ECHO.md), the radar reading agrees with the repeated-delay prediction on 171 first returns and 117 second returns out of 198, with **110** joint agreements. On the two larger menus the second return agrees on 301 of 660 and 529 of 1,485. In fact its radar interval in half-periods is exactly $1+P$ throughout. The [relay test](../returns/peer/relay/README.md) gives $1+P+Q$ under repeated directed delays. Thus the missing increment is precisely the recorded bit $Q$. This is an exact comparison between two ways of dating the return. An independent physical calibration remains open.

## Replay

Run `python3 -IBS check.py` to verify the bounds from the projected records. `python3 -IBS rebuild.py` replays the signed payments and both report directions, checks the direct matches and the selection of the pilot, and reproduces the projection. In each reader's row the four entries are the payer and the latest counts since the cut from 131, 170 and 135 in that order. To reproduce the native acquisitions with NumPy and the reference build tools run `python3 -IB acquire.py` and `python3 -IB extend.py`. Both check both service traversals. No global time, unit in seconds or field strength is supplied by the experiment.
