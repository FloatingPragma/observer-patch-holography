# Can the next paid burst be an independent proper clock?

**2a and 2b · Level-indexed repair v0.1, bounded Level 202, seed 1486.** Two comparisons discriminate between proposed clocks for the [plane pulse][fit]. If the supported sponsor 19 waits four units of proper time between payments while the other electronics follow the pilot, **38 must reach 21 before 8 on both priorities**. If the plane covers the whole laboratory and sponsor 40 waits four proper units, **38 must reach 23 before 40 on both priorities**, even if every worker also uses proper time. The signed receipts reverse both orders. Under the assumptions below these clock identifications fail for *every* split of the calibrated step between flight and handling. The original phase-controlled fit survives.

This extends the [equal flight and handling test](../../../experiments/tidal_shape/reply_area/three/echo/ring/pitch/transfer/list/click/arms/twins/exchange/pulse_clock/README.md) to arbitrary positive splits and mixed clocks. [What can a local controller learn in time?](GAIN.md) · [Intervals between receipts](../threshold/README.md)

## What the observers compare

Use [the three-purchase books][panel]. Count payments and receipts from one. Both sponsors have 600 units above reserve, enough for all 200 triple payments without any return. Use the gap-one readings at 10, obtained by matching opening and command. For shift $s$ put

$$
j=82+4s,\qquad k=42+2s,\qquad C=4j.
$$

Immediately after receipt $117+6s$ at 23, read four entries. The first pays 40. Put $z=1$ if the next three are receipts, zero otherwise. This is the [local beam tag][fit] being tested. At 19 receipt $k$ from 8 falls between outgoing triples $j$ and $j+1$. The report there is $k-2+z$. In particular at $s=0$ the bright and blank reports are 41 and 40 on the same turn 82. The first purchase choice changes the tag while the later two choices stay fixed.

The [reader](read.py) finds **48 bright pairs and 48 matched blank pairs**. Each pair changes just the installed priority. All give these readings.

| Receiver | Receipt numbers, inclusive | Ordinary payers | Reversed payers |
|---|---|---|---|
| 23 | $124+6s$ to $126+6s$ | 10, 38, 40 | 40, 38, 10 |
| 21 | $64+3s$ to $65+3s$ | 8, 38 | 38, 8 |

These are deterministic comparisons on one opening family. They were identified retrospectively. The paid measurements are local orders, reports, grants and capacities. The dates below belong to the proposed calibration.

## Timing and source hypotheses

* Use [the arrival calibration][ties]. Priority permutes only simultaneous arrivals. It cannot change service or transit times. Along each directed link match payments in order. Thus an order reversal of the same two payments forces equal arrival dates. A detector pooling nearby dates could also reverse them.
* Use comparison units in which every live link takes $0<f<2$, handling takes $h=2-f$, and recovery takes four. A worker spends available units above one in door order at the earliest eligible time, up to three together. An intake with no backlog needs the handling delay. A threshold grant joins at the end of that intake. The [four opening coincidences and one overload][ties] fix the sponsor periods, relative start and recovery before the proposed pulse on the direct test. Transfer those settings across the remaining trials. The early reversals share a common opening. Allowing different link flights or handling delays would require a fresh calibration. Sponsor 19 starts at zero and 40 at two. The pilot counts chart time. No duration per simulator operation is assumed.
* Scale the [laboratory][chart] with $f$. The ring is at $Z=0$, 19 at $+f$ and 40 at $-f$. All supported sites stay put. Light takes coordinate time $f$ even in the conformal metric. Use one pulse on the first marked link from 8 to 19. In the pilot fit 8 sends at $U=C-2$ so the upward ray has $u=t-Z=U$. Fix the pulse **in advance** about that value even when testing a different clock.
* Use $d\tau=dt/F(t-Z)$ and $G(u)=1/F(u)$. On the blank $F=1$. On the bright preparation take the [proposed profile][fit], equal to one up to $u_0=U-a$, then $\cosh(\alpha(u-u_0))$ until $U+a$, followed by its tangent line. Assume $0<a\le 2$ and $\alpha>0$. Thus $0<G\le1$ and $G$ strictly decreases after onset. The tag-to-stress correspondence and the metric are hypotheses. No pulse strength was inferred from the reports.

The two alternatives below change the clock used for the indicated delay, keeping its blank calibration and the opening. The order logic is exact only with the stated timing and priority rules.

## Which payments meet?

Here are the [pilot dates][fit] relative to $C$. An incoming payment has date equal to its sender's date plus $f$. The reader checks the original fit at $f=1$ against the signed books. Changing $f$ preserves every group and threshold because issues have even dates, arrivals stay between the same consecutive even dates and $f+h$ stays fixed. Induction then preserves every eligibility and recovery comparison.

| Observer | Relevant issues in the pilot fit |
|---|---|
| 19 | At $-4$ and $0$ the last payment of each triple goes to 8 |
| 40 | At $-6$ and $-2$ the last payment of each triple goes to 23 |
| 21 | At $-4$ pays 38 |
| 38 | After its issue at $-10$, receives from 21, pays 23 at $-2$, receives from 23 and pays 21 at $+2$ |
| 23 | After paying 10 at $-4$, receives the three payments in the first comparison, pays 38, 40, 10 at $0$ |
| 8 | Pays 19 at $-2$, receives from 19 and pays 21 at $+2$ |

At 8 and 38 the indicated previous bursts leave exactly the one reserved unit. There is no earlier grant to enable the next payment. For example on shift zero, direct hold, spacing 2, choices 111, 8 receives from 19 on entry 251. Its extra grant is made **on that prefix**. Entry 252 pays 21. At 38 entries 128 and 129 receive from 23 and pay 21. The payments meet at 21 on entries 128 and 129.

## Test 1 · Only 19 uses proper time for its funded period

Keep the other devices pilot-controlled. The prior issue of 19 is at $C-4$, before onset there. Let $S$ be the date of the next triple. By $C$ its clock has accrued

$$
\int_{C-4}^{C}G(t-f)\,dt < 4 .
$$

Indeed the integration in $u$ includes $[U-a,U]$ for every allowed $f$. On its last half $G\le 1/\cosh(\alpha a/2)$. Even at a maximum rate of one afterwards the payment must be late by at least

$$
S-C\ \ge\ \tfrac a2 \left(1-\frac{1}{\cosh(\alpha a/2)}\right)>0 .
$$

The independent arm runs as before. The payments enabling 23's burst at $C$ were issued at $C-2$ and cannot depend on the late triple. Thus 38 reaches 21 at $C+2+f$. The new intake at 8 cannot enable a payment to 21 before $S+f+h$, reaching 21 at or after $S+2+f$. This gives **38 first on both priorities**, contradicting the second comparison. Equivalently the measured reversal imposes $S\le C$ even with only a lower bound $h$ on handling at 8. A detector with coincidence tolerance $\eta$ would instead impose $S\le C+\eta$. The bound above would then need to exceed $\eta$.

## Test 2 · Both sponsors, or even all devices, use proper time

Extend the assumed plane to **the whole laboratory**. Give 40 a four-proper-unit period. At 38 allow either pilot or proper handling and recovery. The other devices may also use either clock. The ring is unaffected through $C-4$ since $u_0\ge C-4$. At 40 the preceding triple is at $C-6$ with $u=C-6+f<C-4$. No earlier change from 40 can reach the ring since its next triple can only be delayed. Thus 21 sends to 38 at $C-4$ and 38 receives at $b=C-4+f$. Its previous issue was at $C-10$, so recovery already ended before the pulse.

Let $t$ be the next issue of 38, going to 23. We have $t\ge C-2=U$ and

$$
\int_b^t G(v)\,dv \le h .
$$

This is equality for proper handling, and follows from $t=b+h$ for pilot handling. By this same date 40 has accrued

$$
\int_{C-6}^t G(v+f)\,dv
\ \le\ 2+f+\int_b^t G(v+f)\,dv
\ <\ 2+f+\int_b^t G(v)\,dv
\ \le\ 4 .
$$

Strictness holds on a positive interval just before $U$ since $b<U$, $a>0$ and $f>0$. So 40 must send later than 38, and both have the same remaining flight. This gives **38 first on both priorities** at 23, contradicting the first comparison. The argument also tests 40 alone with all other electronics on the pilot. A plane confined to the vicinity of 19 need not affect 40.

## What survives

The published pilot rule predicts every tested book on the bright and blank settings. A device that advances its payment phase at rate $F$ per proper unit would also keep exactly that schedule. A flat account with $z$ tagging a change in traffic alone retains the same arrival comparisons. The payments therefore discriminate against particular clock and pulse assignments. They do not measure a proper interval inside a handling step. They leave the travel fraction free and supply no independent stress calibration, free-body tide or gravitational coupling. A comparison with a separately calibrated, freely running frequency reference would distinguish phase control from proper clock response.

Run **python3 -IBS read.py** in this directory. It verifies the archived digest, checks the [early calibration][ties], reads the two local orders before applying dates, matches directed payments, recomputes grants, reports and stops, and checks the relevant funding and pilot dates. The strict inequalities for the continuous family are proved above.

[fit]: ../../../experiments/tidal_shape/reply_area/three/echo/ring/pitch/transfer/list/click/arms/twins/exchange/FIT.md
[panel]: ../../../experiments/tidal_shape/reply_area/three/echo/ring/pitch/transfer/list/click/arms/twins/exchange/THREE_PROBES.md
[ties]: ../../../experiments/tidal_shape/reply_area/three/echo/ring/pitch/transfer/list/click/arms/twins/exchange/TIES.md
[chart]: ../../../experiments/tidal_shape/reply_area/three/echo/ring/pitch/transfer/list/click/arms/twins/exchange/PREDICTION.md
