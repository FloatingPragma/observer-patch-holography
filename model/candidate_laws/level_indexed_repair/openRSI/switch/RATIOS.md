# Three receipt clocks force a spread greater than 1 + √3

**2a and 2b · OW-27 · Bounded Level 202, q97, seed 1477.** Take the [eight continuations](../../experiments/tidal_shape/loops/HIDDEN.md) at observer 18's receipt 57. In any assignment of comparable durations respecting the recorded order, **at least one of 5, 44 and 46 has a longest receipt interval more than $1+\sqrt3$ times its shortest**. This is sharp. Any larger spread cap works across all 78,080 entries when only those three clocks are constrained. Removing any one clock lets every cap above two work.

This tests one specific calibration requirement. Each observer dates consecutive receipts in its own book. To compare nested intervals, require that those durations in converted units arise from a strictly order-preserving assignment to the matched events on each trial. The conversion factor per observer is constant across the tested readings and releases. Origins are free. We impose no price table, repeated travel times, synchronization signal or dynamics for the clocks. A variable rate of conversion could contribute to the required spread in converted durations. No attribution to gravitational time dilation follows.

## Two chains give the lower bound

Use [original B and moved A](../../experiments/tidal_shape/loops/HISTORY.md) with ordinary priority. In moved A one unit is transferred from 46 to 14 in the preparation. Write $v[j]$ for receipt $j$ at $v$. Each strict comparison uses local order and matched payments. The [reader](ratios.py) verifies the whole chains in the two books of the network.

* B gives $44[150]\prec5[254]\prec5[255]\prec46[188]\prec46[189]\prec44[151]$.
* Moved A gives $46[187]\prec5[256]\prec5[257]\prec5[258]\prec44[151]\prec44[152]\prec46[188]\prec46[189]\prec46[190]\prec5[259]$.

Let $x,y,z$ be the shortest gaps between successive receipts at 5, 44 and 46 respectively. Only pairs of receipts after the cut on the same trial are included. Let $K$ bound each reader's longest gap divided by its shortest. The B enclosure at 44, then the moved A enclosures at 46 and 5, give
$$
 Ky>x+z,\qquad Kz>2x+y,\qquad Kx>y+2z .
$$
With $q=\min(x,z)$ this forces $Kq>2q+y$ and $Ky>2q$. Hence $K(K-2)>2$. **Even moved A alone forces a spread above two** on the pair 5 and 46, without any transfer across releases.

## Sharpness on all eight continuations

Set $K_0=1+\sqrt3$. For a limiting construction allow ties on causal comparisons and constrain every successive receipt gap at 5 and 46 to $[1,K_0]$ and at 44 to $[\sqrt3-1,2]$. All three bands have ratio $K_0$.

The exact replay constructs feasible dates on both preparations, original and moved, under both priorities. It uses 2,338 selected receipts giving **2,314 gaps**. For an inequality $t_v\ge t_u+w$, put an arrow of weight $w$ from $u$ to $v$. Use zero on every local order and matched payment. Add a forward arrow at the lower endpoint of each band and a reverse arrow at the negative upper endpoint. Starting at zero, raise any violated receiving date. All arithmetic is on integer pairs representing $a+b\sqrt3$. The replay checks the resulting dates against every original dependency and both bounds on each interval independently of how it found the dates.

To restore strictness, add a small positive multiple of any topological numbering of the original causal graph to the dates. Every order becomes strict. All three spreads are continuous at the limiting dates since the gaps are bounded away from zero. Thus every cap strictly above $K_0$ works. Repeating with each pair alone and common band $[1,2]$ gives the removal control. The numbering provides a mathematical witness of consistency. It supplies no physical elapsed time.

## Which exterior clock could check 27?

On B let $N$ be the duration of $27[205]\to27[206]$. On moved A let $D$ be the duration of $27[207]\to27[209]$. The [eleven-entry clock test](../../experiments/tidal_shape/loops/HISTORY.md) predicts $N>D$ if the matched intervals at 5 have equal price. Here allow **one** exterior observer to date its full sequence of receipts in both trials. Keep all other books ordered and all other dates free. The table lists every single exterior reader giving a nontrivial bound. Each row is a separate experiment.

| Reader | Its interval on B | Its interval on moved A | Bound on $N/D$ from the ratio B divided by moved A |
|---:|---|---|---|
| 0 | 228→230 | 233→234 | Strictly above |
| 5 | 253→255 | 258→259 | Strictly above |
| 14 | 253→254 | 255→256 | Strictly above |
| 31 | 202→204 | 202→205 | Strictly above |
| 44 | 149→151 | 151→152 | Strictly below |
| 46 | 186→190 | 188→190 | Strictly below |
| 69 | 109→112 | 111→112 | Strictly below |
| 71 | 134→138 | 135→137 | Strictly below |
| 96 | 105→109 | 106→108 | Strictly below |

For example, if the single interval at 14 on B lasts at least as long as the one on moved A, $N>D$ follows without any price assignment at 5. The table requires a stable relative unit between the target clock and the exterior reader. Its value cancels.

**Why the bounds are sharp.** For an event, take the last dated exterior receipt that precedes it and the first that follows it in the causal order. Missing endpoints give infinities. If the target start and end have open brackets $(a,b)$ and $(c,d)$, a duration $s>0$ is possible precisely when $(a,b)$ meets $(c-s,d-s)$. Indeed the two dates then respect all comparisons between already dated events. Insert each remaining event between its latest dated ancestor and earliest dated descendant. A finite strict order always leaves room. Thus the interval of possible durations is
$$
 (L,U)=(\max(0,c-b),\,d-a).
$$
Use the two trials independently to obtain $(L_B/U_A,U_B/L_A)$ for the ratio, with zero and infinity for missing constraints. The replay searches the full causal past and future in both trials. For 27 no single other reader bounds both ends. For the alternate comparison $46[187]\to46[188]$ on B against $46[188]\to46[190]$ on moved A, **31 alone bounds both ends**. Its lower ratio uses 202→203 over 202→205. Its upper uses 201→204 over 203→204.

## Earlier payer or drifting unit?

The two intervals at 14 both consist of paying 5 and hearing 5. The previous payer was 31 on B and 29 on moved A. A fixed clock can assign cost two to a receipt ending in $+29,-5,+5$ and one otherwise. This changes the response to the earlier payer with **no change of conversion**. The ratio from 14 is now $1/2$. The replay extends all of 14's dates with $N/D=1$ and with $N/D=5/6$ to the 19,532 entries on these trials. If only 14 is dated, the exact permitted range is $(1/2,\infty)$.

One can add a clock at 5 and still realize this twofold contrast at 14. The following is a separate control. Price the first and each later receipt in order, using the listed overrides.

| Reader and rule | Strict example | Addition 1 | Addition 2 |
|---|---:|---:|---:|
| Both, default | 1 | 0 | 0 |
| 5 hears 14 | 65 | 0 | 2 |
| 14 hears 5 | 68 | 0 | 2 |
| 14 ends in $+31,-5,+5$ | 33 | 1 | 0 |
| 14 ends in $+29,-5,+5$ | 66 | 0 | 3 |

In the strict example begin the sum at 14 with zero, and at 5 with 70 on B and 68 on moved A. These are free offsets. Begin both additions at zero. The replay extends the strict example to the whole order and both additions to weak orders on the same events. Adding any nonnegative multiples preserves the strict comparisons. Thus every positive ratio of these two costs at 14 is possible even with some common payer-based clock at 5. This does **not** reverse the prediction from 5. In this control 5's lower ratio is two, so $N/D>2$. The other launch equalities of the eleven-entry test are outside these controls.

**A check within B alone.** Let $a$ and $b$ be the costs at 14 of the suffixes beginning with 29 and 31, in that order. The order gives
$$
 5[228]\prec14[227]\prec14[235]\prec5[236],\qquad
 14[253]\prec5[253]\prec5[255]\prec14[254].
$$
The first enclosed span has two occurrences of $a$, at 230 and 233. The second outer span costs $b$. Therefore $a=2b$ requires that **5’s 228→236 span last more than four times its 253→255 span**. This uses no price table at 5. An independent interval reading there can test the proposed payer dependence without any cross-release conversion.

**A second sharp bound with 11 entries at 5.** Let $R,S$ be 5's durations on B from 252 to 253 and 253 to 255. If 5 uses a common price per last eleven signed entries in both trials, its moved A span 253→260 costs $3R+2S$. Its seven histories match those on B ending at 253, 254, 255, 253, 254, 255 and 253 in order. This span strictly encloses 14's moved A span 251→258, including two occurrences of $a$. Hence
$$
 3R+2S>2a=4b>4S,\qquad R/S>2/3.
$$
Both strict bounds at 5 can be approached together. The [integer check](ratios.py) gives a further weak assignment with $(a,b)=(6,3)$ and $(R,S)=(2,3)$, and duration 12 on 5's earlier 228→236 span. Adding arbitrary positive multiples to the strict example preserves $a=2b$ while the ratios approach $2/3$ and four. The second bound uses cross-release price transfer, unlike the first.

Run **python3 -IBS ratios.py** for the order checks, clock constructions and controls. [The archive reader](../../experiments/tidal_shape/loops/history.py) supplies the eight word sets and directed matches. The clocks in the constructions are possibilities on those words. Measuring a physical interval still requires a calibrated process.
