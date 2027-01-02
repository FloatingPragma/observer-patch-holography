# Can 19 keep slowing after the marked receipt?

**2a and 2b · Level-indexed repair v0.1, bounded Level 202, seed 1486.** Observer 19 receives a report from 8. Its next two funded bursts participate in a return through 8 and 21. If the period before the marked event was $P$ and subsequent periods never fall below $P$, **the interval between those two bursts must be exactly $P$**. The proof allows different flight times in each direction, different handling and recovery intervals at the two relays, and arbitrary timing elsewhere. It needs no date from a different preparation.

This rules out a proposed independent proper oscillator on 19 under the [positive plane pulse][fit] with the two relays still on their original timers. The books remain compatible with pilot control. A [separate test at 23](PLANE.md) addresses the case when the whole laboratory is affected.

[One incoming mark at 38](ONE_FRAME.md) · [A sharp clock tradeoff](ONE_PERIOD.md) · [One more entry at 8](RELAY_SQUARE.md) · [Two raw counts](CURRENT_WORDS.md) · [A wider square](EXPANDED.md) · [The return at 8](RETURN_HOLD.md)

[Three loops with local frequency units](LOOPLIGHT.md) · [Two payment intervals and a direction](PAID_PAIR.md) · [Sharp exposure for eight books](MARGIN.md) · [An echo with uneven clocks](RATIO.md)

[Three returns without the clock at 8](MOTION.md) · [What 8's accelerometer would read](IMPULSE.md) · [Two identical registered calendars](STAR.md) · [Seven dated directions](SIGHT.md)

[Fixed registration delays](STATIC.md) · [Unknown distances](UNEQUAL.md) · [First light versus registration](ECHO.md) · [Changing the thresholds](MENU.md) · [Two orders test every plane direction](DIRECTIONS.md) · [Changing relay times and the matched controls](MATCHED.md) · [Reader](read.py) · [Preparation and tag](../../phase_marks/FIVE.md) · [Earlier common-flight test](../burst/README.md) · [Thresholds on the same receipts](../threshold/README.md)

## Paid comparisons

Use all 704 settings of the three panels. Both sponsors 19 and 40 have 600 units above reserve. Each makes 200 triple payments. The third payment of each triple from 19 goes to 8. Count from one and put
$$
K=42+2s,\qquad T=82+4s
$$
for shift $s$. Receipt $K$ at 19 lies between triples $T$ and $T+1$. Its report is $K-2+z$ where the independently read tag $z$ at 23 is one for a payment to 40 followed by three arrivals immediately after receipt $117+6s$, zero otherwise. There are 88 bright and 264 dark or blank **priority pairs**.

At each of 8 and 21 take maximal runs of receipts and of payments. Every run of receipts has distinct payers, and reversing priority reverses the entire run. Each following run of payments spends exactly the available balance above one, including any local grant. There are at most three payments. At 8 every intake includes 19, so number each intake and its response by the corresponding triple of 19. Match occurrences separately along each directed contact.

At 8 a payment from 21 arrives with 19 at each of the following five indices relative to $T$. Between successive such payments from 21, its book has exactly two intakes and two responses, counting the response paying 8 at the right endpoint. Both intakes include 8. The middle columns identify the two payments by their intake number at 8 relative to $T$.

| Earlier return to 8 | First input at 21 from 8 | Second input at 21 from 8 | Next return to 8 |
|---:|---:|---:|---:|
| −13 | −12 | −10 | −9 |
| −9 | −8 | −6 | −5 |
| −5 | −5 | −3 | −2 |
| −2 | −1 | +1 | +2 |

The [reader](read.py) obtains every row on both priorities of every pair from the books, without assigning dates. The repeated indices −5 in one row are at different events. At 8 the return from 21 is received before the payment back to 21.

## What the dates mean

Assume priority acts only within a simultaneous intake and leaves emission, transit and response times unchanged. Each reversal then establishes a tie. Assume a single date per payment burst, with eager spending up to three units and one kept in reserve. A threshold grant joins its intake. These rules make each listed receipt run one intake, and the following payments one burst. Coarse coincidence bins would require error bounds.

Use any comparison chart with fixed positive directed delays $d_{19,8},d_{8,21},d_{21,8}$. Only 8 and 21 need fixed handling times $h_i$ and recovery times $w_i$. They respond at the later of the end of handling and the end of recovery from their previous burst. Observer 8 starts ready. The payers on the other arms may have any timing consistent with the observed ties. No external comparison of proper clocks, equal links or date of origin for the sponsors is used.

Write $s_i$ for the emission date of triple $i$ at 19. Subtract $d_{19,8}$ from the dates at 8, so arrival $i$ there has date $s_i$. The response dates $x_i$ at 8 satisfy
$$
 x_1=s_1+h_8,\qquad x_i=\max(s_i+h_8,x_{i-1}+w_8).
$$
Translate each response date at 21 by $d_{21,8}-d_{19,8}$, even when the payment goes elsewhere. A response paying 8 then has translated date $s_i$ at a tie. Put $H=d_{8,21}+h_{21}+d_{21,8}$. For each table row add $T$ to its four entries, calling the indices $l,a,b,j$. Applying the response rule twice gives
$$
 s_j=\max(x_b+H,\ x_a+H+w_{21},\ s_l+2w_{21}). \tag{1}
$$

## Three earlier returns calibrate the fourth

Suppose 19 is regular at period $P>0$ from its first burst through $T-2$. This is an oscillator hypothesis. The first recurrence then gives $x_i=x_1+(i-1)Q$ on that range, where $Q=\max(P,w_8)$. The third row gives $2w_{21}\le3P$. In the first two rows $s_j-s_l=4P$ and $x_b-x_a=2Q>w_{21}$. Hence $s_j=x_b+H$ in both. Subtracting yields $4P=4Q$. Therefore
$$
 w_8\le P,\qquad w_{21}\le3P/2,\qquad
 h_8+d_{8,21}+h_{21}+d_{21,8}=P .
$$
In particular only a sum is fixed. Individual flights remain free.

If the next three intervals through $T+1$ are each at least $P$, the 8 responses remain prompt, $x_i=s_i+h_8$. In the last row $x_b-x_a\ge2P>w_{21}$, and $x_b+H=s_{T+1}+P\ge s_{T-2}+4P$. Thus
$$
 \boxed{s_{T+2}-s_{T+1}=P.}
$$
If 19 stayed regular through $T$ but the next interval can also shorten, the exact last-row equation instead reads
$$
 s_{T+2}-s_T=\max\{s_{T+1}-s_T+P,\ w_8+P,\ w_{21},\ 2w_{21}-2P\}.
$$
For $P=w_8=1$, $w_{21}=3/2$, a first interval $3/4$ admits a return at two, while $5/4$ requires $9/4$ and excludes $5/2$. These are tests of the local equation alone. Other stations can impose further restrictions.

## A proper oscillator would miss the return

At supported 19 let $d\tau=dt/F(t-Z_{19})$ in the [proposed fit][fit]. Give each funded interval a fixed proper duration $P$. Centre the positive pulse at reception $K$, with onset at most $2P$ before it in chart units. Before onset $F=1$. Thereafter $F>1$, including the prescribed linear tail. Every chart interval is at least $P$, so the pulse cannot start before triple $T-2$. The calibration above applies. The entire interval from $T+1$ to $T+2$ is after the centre. Its chart length must exceed $P$, contradicting the predicted return.

The independent oscillator and the conversion from tag to pulse are hypotheses. A phase-controlled sponsor, a compensating change in handling or flight, or a flat traffic interpretation can escape this argument. The books constrain which devices can be interpreted as clocks under transferable delays. They supply no independent value of elapsed proper time.

Run **python3 -IBS read.py** here. The reader checks the three archived digests, both sponsor registers, the grants, tag, worker balances, priority reversals and matched payments. The controls concern equation (1). The strict timing implications are the proofs above.

[fit]: ../../../experiments/tidal_shape/reply_area/three/echo/ring/pitch/transfer/list/click/arms/twins/exchange/FIT.md
