# What 8 learns from the first payment

**2a and 2b · Level-indexed repair v0.1 · bounded Level 202 · seed 1486.** Observer 8 can identify where 19's working payment falls among its three issues. The answer reaches 8 on its **first receipt**, while the credit it reads from 19 is still zero. On the three-issue clock considered below, this fixes which third of the turn contains a return. The position inside that third remains a calibration choice.

[Stopped records](stopped.json.gz) · [Native acquisition](acquire.py) · [Independent replay](check.py) · [Companion comparison at 23](../../../../../../../../experiments/tidal_shape/reply_area/three/echo/ring/pitch/transfer/list/click/arms/twins/exchange/SPACING.md)

## An extra field on the receipt

Run the [two-source preparation](../../../../../../../../experiments/tidal_shape/reply_area/three/echo/ring/pitch/transfer/list/click/arms/twins/README.md) with four choices of occupation at 21 and 38. Give 23 no extra grant or one after receipt 64, 65, 66 or 67 from 40. Use both receipt priorities. Within each of these 40 settings rotate the starting doors of 19 and 40 independently through all nine choices. Each sponsor can pay a complete triple, including two payments to the collector.

Register 8 with 19. Stop service at the first payment from 19 to 8. The direct frame in [service.c](../../../../../../../../service.c#L52-L63) gives the [journal](../../../../../../../../engine.py#L334-L341) field `peerFirstGateway`. At this stop the echo field at 19 is empty. Stop again at 19’s next receipt from 8, its tenth signed entry. Repeat both traversals, then continue to the archived end.

| First gateway read at 8 | Credit from 19 | Position of the working issue | First gateway echoed back at 19 | Runs |
|---:|---:|---|---:|---:|
| 0 | 0 | Third | 0 | 120 |
| 1 | 0 | Second | 1 | 120 |
| 7 | 0 | First | 7 | 120 |

The gateway labels correspond to starting doors $h=0,1,2$. Only door 2 pays the relay. Given $h$, the working issue is number $3-h$ in every triple. The replay checks 56,772 complete gaps around receipts at the two sponsors. A receipt between triples has $h$ completed issues since the preceding working issue and $3-h$ issues to the next working one.

**Control.** Hide the direct frame and the sponsors’ outgoing door labels. Within every group of nine, all six interior words, the pulse location, sponsor issue and receipt patterns and the carried credit lists at 8/19 and 19/40 agree. A count-only reader cannot recover the starting door on these copies. The registered direct frame supplies additional information.

## A common comparison of the two clocks

Test these extra assumptions on the paired records.

1. Each sponsor has period $T$ between working issues. All three issues have spacing $T/3$.
2. Put a receipt halfway between the issues surrounding it. Extend that convention to an initial receipt. Its phase from the preceding working issue is $r=(2h+1)T/6$.
3. Give every matched issue-to-signed-receipt interval the same duration $d>0$. Leave service at intermediate registers free, preserving the signed order. A signed receipt can include processing.

For working issues write $A_i=iT$ at 19 and $B_i=iT-p$ at 40. This uses an arbitrary origin for comparing records. Let $b=1$ if 23 reads its contact from 40 in incoming slot zero, and $b=0$ for slot two. Let $s=1$ when the laboratory starts 19 first, otherwise zero. The following alignment works on every tested setting.

$$
p=T-r_{19}+bT/12-sT,\qquad 0<d<T/12.
$$

The first gateway is available immediately to the registered neighbour. The slot is a reading at 23 and the activation order is a preparation label. The rule combines those comparisons. A local receipt alone does not identify the relative origin. In the exchange panel, [23 can also infer priority from the order of incoming payments](../../../../../../../../experiments/tidal_shape/reply_area/three/echo/ring/pitch/transfer/list/click/arms/twins/exchange/SPACING.md#when-can-23-tell-the-receipt-priority) by its eighth intake. An observer using this comparison to forecast a return must first receive all the necessary reports.

### Why the relative origin has to change under these assumptions

Consider the [original archive](../../../../../../../../experiments/tidal_shape/reply_area/three/echo/ring/pitch/transfer/list/click/arms/registered.json.gz), with 40 starting, $h_{19}=0$ and $h_{40}=1$. Because every transfer takes $d$, two incoming payments at one receiver give the order of the corresponding issues. Use $S_{u,v}$ for the specific issue from $u$ to $v$ in each chain.

* **Ordinary priority.** Give 8 two units, 21 three and 38, 10, 3 one each. Follow the first return to 19 after $A_1$. The issue of this return precedes 8's second issue to 3. At 3 this precedes the first payment from 10. Observer 10 next pays 23, which receives it before the second working payment from 40. Thus

$$
A_1+r_{19}-d=S_{8,19}<S_{8,3}<S_{10,3}<S_{10,23}<B_2.
$$

* **Reversed priority.** Give 8 six units and one each to 38 and 3. The third working payment from 40 reaches 23 before a payment from 38. Observer 38 then pays 21. That payment reaches 21 before the next one from 8. Observer 8 later issues the return reaching 19 after $A_2$. Thus

$$
B_3<S_{38,23}<S_{38,21}<S_{8,21}<S_{8,19}=A_2+r_{19}-d.
$$

At these hands the ordinary lead must be **below** $T-r_{19}+d$ and the reversed lead **above** it. The two preparations differ as well as the priorities. This excludes a common lead across the menu. It cannot by itself identify the cause of the shift.

Why $T/12$? In a recorded short exchange, 19 pays 8 and receives a reply before the next working issue. With $h_{19}=0$ the return phase is $T/6$, hence $2d<T/6$. To support that whole open range **without retuning the leads for different delays**, the ordinary lead can be at most $T-r_{19}$ by taking $d$ down to zero. The reversed lead must be at least $T-r_{19}+T/12$ as $d$ approaches the upper limit. The proposed rule attains the minimum change for this pair of starting doors. We choose the same shift at other hands. Other rules that vary by preparation or change the receipt phase remain possible.

## Tests on the complete books

For each setting the replay fixes every sponsor issue and receipt. Each other issue receives an unknown date and its matched receipt receives that date plus $d$. It checks every local adjacency and every payment, including a family of placements covering the midpoint convention below. These assignments certify existence on the finite records. They allow other stations’ intervals to vary by run.

| Panel | Settings |
|---|---:|
| Nine rotations with stopped readings at 8 | 360 |
| [Door and echo purchases](../arrival/README.md) | 240 |
| [Earlier eight-register experiments](../RELAYS.md#spacing-every-issue) | 956 |
| [Transfer to both start orders](../../../../../../../../experiments/tidal_shape/reply_area/three/echo/ring/pitch/transfer/list/click/arms/twins/exchange/README.md) | 3,240 |

All 4,796 entries pass. Deduplicating the eight signed words together gives **4,378 distinct sets**. The last panel contains 3,096 such sets, of which 206 already occur in the first three. The transfer prediction was made before checking that last panel with this rule. It uses existing records.

**Failed control.** The earlier alignment based on the two starting doors alone, $p=T/2+(h_{40}-h_{19})T/6-sT$, passes the 360 and 240 settings at $d=200$. It fails even weak order on 8 of the 282 original settings and 64 of the 512 paired drives. We used these conflicts to construct the revised comparison.

## Can the receipts move?

Yes. Keep the issue dates and the alignment above fixed. Work in comparison units with $T=6000$. Retain the original range $0<d<500$ for this test. Remove both midpoint assumptions. Place the receipt at 19 at $2000h_{19}+x$ after its preceding working issue. At 40 use $2000h_{40}+y_{h_{40}}$. Use the same $x$ at 19 for all starting doors and one $y$ per starting door at 40 across the whole panel. Each is the position within a gap of length 2000.

The **exact allowed positions in this family** are

$$
500+d<x<1000+d,\qquad 2d<y_0<2000,\qquad
0<y_1,y_2<2000.
$$

**Necessity.** The two opposing chains above give $5000<6000-x+d$ and $5500>6000-x+d$. At door 0 a working payment from 40 reaches 23, which pays back after receiving it. The receipt at 40 is in that same turn, so $2d<y_0$. For instance, with ordinary priority, empty sources, no pulse and starting doors $(0,1,0,2,1,1,0,0)$, entry 9 at 40 reaches entry 5 at 23. Entry 6 at 23 reaches entry 10 at 40, counting from one. The remaining bounds follow from the local order. A corresponding return to 19 requires $2d<x$, already implied on this interval.

**Sufficiency.** Each setting uses just one of the three $y$ values. At $d=0,500$ take both limits of $x$ and both limits of that $y$. The replay exhibits weak assignments at all eight corners and a strict one at $(d,x,y)=(200,1000,1000)$. Every interior point is a convex combination with positive weight on this strict witness. All date equalities are affine, so interpolation preserves every payment and makes each local order strict. Interior service times can differ between runs.

**One common convention.** If 19 must use the same $x$ for *every* possible $d$ in this range, taking the two limits forces $x=1000$. That recovers its midpoint conditional on this additional requirement. At 40 the middle third stays completely free. A single realized delay does not justify imposing robustness over the whole interval. The upper limit 500 was proved with the midpoint at 19. We make no exclusion above 500 when $x$ can change.

## Which prediction survives?

At 40 with starting door 1 the gap to the next working payment can be anywhere in the middle third of a turn. In the [pulsed echo test](../arrival/README.md) remove both endpoint waits using the last eligible dispatches. The replay checks the sums of the two legs in either orientation,

$$
L_1=3T+x+(2000+y_1),\qquad L_2=4T+x+(2000+y_1).
$$

The midpoint example gives $11T/3$ and $14T/3$. With one calibration across paired runs the extra duration is **exactly one turn**, wherever the two receipts fall in the allowed region. Even if only $y_1$ varies between runs, the excess lies strictly between $2T/3$ and $4T/3$. Both bounds are sharp since the two positions can approach opposite ends independently. The ten link times sum to $10d$ in each case. Relay service can account for the entire difference.

The gateway and echoed label are native readings. Regular issues, a common period, the alignment and equal transfer times remain hypotheses. An independent measurement of the gap at 40 could distinguish the surviving placements. This example supplies neither a metric distance nor a gravitational delay.

Run `python3 -IBS check.py` here. With the model dependencies run `python -IB acquire.py` to reproduce the stopped records.
