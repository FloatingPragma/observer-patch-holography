# One comparison at 110 would fix the remaining intervals at 0 and 5

**2b · Bounded Level 202, q97, seed 1477.** On the powered path 3–0–5–12 take B at 0 and W at 5. Assume repeatable directed delays between the [intake closes](../../INTAKES.md) specified below. In units of one B–W round, the signed books fix **818 of 826** intervals between successive closes at these two readers. The other eight all depend on **one contrast on observer 110's own clock**. The measured order alone already rules out equal increments per intake at both readers together.

**[What if the prices can change between purchases?](CLOCK.md)** Then 814 intervals are fixed. Two earlier marks from 75 distinguish five cases at 110 with identical local signed books, including a changed grant with a different implied duration. Both marks reach 110 before the interval starts.

[Eight purchases][panels] · [Replay](read.py) · [Two-clock criterion](../TWO.md) · [Separate five-reader apparatus](../launch/README.md)

## Which comparisons are available?

Use the A and B openings at 18's receipt 57, with the original purchase or one unit moved from 46 to 14, and both intake priorities at 27. Each reader reports its ordered issues and receipts. Match by ordinal on each directed contact. Number a close by the lifetime credit at the end of a maximal consecutive run of receipts. B and W start occupied, so any receipt requires an issue before the next opportunity to take receipts. The books identify every close. Keep strict order even within a run.

The following enclosures hold at both priorities. In each column the first interval spans one intake gap and strictly contains the second, which spans two. A matched payment goes from the first outer close to the first inner close, and one from the last inner close to the last outer close. Here an arrow between closes includes service and intake as described below.

| Purchase and opening | B outside W | W outside B |
|---|---|---|
| Original A | B[227–228] around W[252–254] | W[254–255] around B[228–230] |
| Original B | B[227–228] around W[251–253] | W[253–254] around B[228–230] |
| Moved A | B[233–234] around W[258–260] | W[257–258] around B[231–233] |
| Moved B | B[233–234] around W[257–259] | W[256–257] around B[231–233] |

On each trial the largest ratio of inner to outer gap counts is exactly two in each direction. The replay includes paths through all other books. By [the two-clock theorem](../TWO.md), if only B and W have duration bands with freely chosen units, their spreads must have product strictly above four. This is sufficient for the order test. A common cap must exceed two.

## A stronger test with a fixed delay in each direction

Keep payments between the 162 readers with a resident at the cut, using the first service after an intake. Under the [service rule][law] this gives the first three issues following the close or the shorter run if another receipt or the end intervenes. No further grants arrive. For such a payment from $u$ to $v$, let $d_{uv}>0$ be the delay from the previous close at $u$ to the close of the intake containing that payment at $v$. Assume this delay depends only on the directed pair throughout the eight trials in comparable units. This is a hypothesis about the whole interval. It places no separate price on a launch or flight.

Write $R=d_{0,5}+d_{5,0}$. Each outer duration minus its inner duration must equal $R$. With B measuring $b_o,b_i$ for its outer and inner intervals and W measuring $w_o,w_i$ in its own units, the pair would determine the conversion $s$ from W to B and the round in B's units,
$$
 b_o-s w_i=s w_o-b_i=R,\qquad
 s=\frac{b_o+b_i}{w_o+w_i}.
$$
One pair with measured durations could therefore calibrate a test on the others. The books alone give the events in this comparison.

## The one remaining contrast

On each moved trial the following are matched paths between closes.

* $110[21]\to79[35]\to110[22]$ takes $R$ by the signed path equations below.
* $110[29]\to83[29]\to110[30]$ takes $T=d_{110,83}+d_{83,110}$.

Write $z=T/R-1$. These are the predictions in rounds. Each cell lists the outer duration followed by the inner one for the corresponding enclosure above.

| Purchase and opening | B outside W | W outside B |
|---|---:|---:|
| Original A | 11, 10 | 5, 4 |
| Original B | 14, 13 | 3, 2 |
| Moved A | 20, 19 | $30+z,\ 29+z$ |
| Moved B | 18, 17 | $30+z,\ 29+z$ |

Only B[231–232] in those two-gap spans varies, taking $20+z$ rounds. The corresponding W gap takes $30+z$. Both priorities together give eight affected gaps. No conversion of 110's local unit into B's is needed to read that ratio.

**How the replay proves the transfer.** Form a graph whose vertices are intake closes. Every matched first-service payment in the comparison adds one equation for the difference of two dates. In each connected piece choose a root and sum directed delays along tree paths, subtracting on backward steps. Each remaining edge gives a linear equation requiring agreement of the two path sums. Together they are necessary and sufficient for these edge equalities, since the tree dates then satisfy every edge. Each trial has its own roots. The eight trials share the delay variables.

Integer elimination gives 210 independent equations. For each B or W gap, subtract the two path sums. Both endpoints lie in the same component. With every directed price set to one, the gap would be an even positive integer $2n$. Subtract $nR$ from the symbolic gap. The replay verifies that 818 residuals are in the span of the equations. For each of the remaining eight, subtracting $T-R$ puts the residual in that span. Thus a single measurement of $T/R$ fixes every gap in rounds.

**The ambiguity is real.** Give every directed delay a price of 10,000. Then change the price from 83 to 114 by one unit and the price from 110 to 83 by the opposite amount. Both signs work. The replay constructs dates satisfying every edge equality and every strict local and payment order on all 78,080 entries for each choice. It translates the tree origins until intervening events fit, then checks the individual inequalities. These controls keep $R$ fixed and change $T$ in opposite directions. No change to any payment record is required.

## Removing the direct comparisons

As a separate check supply the stronger hypothesis
$$
 d_{uv}=R/2+\phi_v-\phi_u
$$
on the resident links, with positive directed prices. It gives $z=0$. Remove all B–W payments and all links at 46 from the path equations. Keep the recorded intake groupings. For two closes joined by a remaining path the signed step count times $R/2$, plus the endpoint offset difference, gives their date difference. On original A at either priority all four intervals in the table follow from these other paths alone.

Across the eight trials, 464 of the 540 removed B–W comparisons still have connected endpoints. Every such path gives exactly one net forward step, as the omitted direct equation requires. The other 76 have disconnected endpoints. This checks consistency on the matched endpoint pairs. It does not reconstruct erased books or prove the stronger hypothesis.

Run `python3 -IBS read.py` here. The [source][source] and [listener][listener] archives supply the records. All durations above are conditional implications or constructed controls. No physical unit, clock mechanism or transfer to the isolated 144-grant trials has been established.

[panels]: ../../../../experiments/tidal_shape/loops/HIDDEN.md
[source]: ../../../../experiments/tidal_shape/loops/source.json.gz
[listener]: ../../../../experiments/tidal_shape/loops/listener.json.gz
[law]: ../../../../SPEC.md
