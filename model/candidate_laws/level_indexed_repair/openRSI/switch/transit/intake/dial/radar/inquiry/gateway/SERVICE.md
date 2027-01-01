# Four local intervals test one timing rule

**2a and 2b · Level-indexed repair v0.1 · bounded Level 202 · seed 1486.** Two observers each see one credit tick and the same three-entry word. Their two work purchases cost the same. A proposed common timing rule nevertheless predicts that one interval is longer by the **sum of two other observers' intervals**. The sign follows from receipt order on the second preparation. The conversion from local records to duration is conditional.

[Four-interval check](four.py) · [Native purchases](prices.py) · [Job records](prices.json.gz) · [Clock comparison](service_times.py) · [Grouped issues](groups.py)

## What was measured

Entries count from one after each observer's opening. Match a receipt to its payment by the sender, outgoing door and directed ordinal. The intervals include their two endpoints. Word 423 means receipt at incoming slot 1, issue at door 2, receipt at slot 0. Word 34 is two receipts in slot order 0 then 1. Each interval advances the receiving clock by one.

| Name | Observer and entries | Arrivals in order | Word |
|---|---|---|---|
| $X$ | 8, 239 to 241 | 19 then 3 | 423 |
| $Y$ | 10, 117 to 119 | 23 then 3 | 423 |
| $U$ | 23, 199 to 200 | 40 then 38 | 34 |
| $V$ | 21, 97 to 98 | 38 then 8 | 34 |

* For $X,Y$ use [one grant](../../../../../../../../experiments/tidal_shape/reply_area/three/echo/ring/pitch/transfer/list/click/arms/twins/exchange/visits/EARLIER.md), row 2 of [one.json.gz](../../../../../../../../experiments/tidal_shape/reply_area/three/echo/ring/pitch/transfer/list/click/arms/twins/exchange/visits/one.json.gz). Start 19 first with ordinary priority, single at 10 and threshold 60 at 3. Observer 3 issues to 8 and 10 at entries 119 and 120.
* For $U,V$ use [five grants](../../../../../../../../experiments/tidal_shape/reply_area/three/echo/ring/pitch/transfer/list/click/arms/twins/exchange/visits/README.md), row 391 of [books.json.gz](../../../../../../../../experiments/tidal_shape/reply_area/three/echo/ring/pitch/transfer/list/click/arms/twins/exchange/visits/books.json.gz). Start 40 first with reversed priority, single at 21 and threshold 48 at 38. Observer 38 issues to 23 and 21 at entries 99 and 100.

**Work control.** Buy three issues, supplying a grant only after refusal. At the first receipt in $X$ and $Y$ the price is two grants at both stations. Just after the intervening issue the price is three at both. The next available stop costs zero at 8 and two at 10. That stop includes two more receipts at 8, through entry 243, beyond the comparison. Using it to date entry 241 would use later information. At the ends of $U,V$ the two bills are one each. All purchases used separate copies. Both traversal orders reproduced the original eight journals and the two report lists.

## The implication

In each preparation compare the times of two issues. In the first let $A$ denote 19's issue 286 and $J$ denote 23's issue 239. In the second let $B$ denote 40's issue 236 and $L$ denote 8's issue 197. These letters are labels in a reconstruction of the observers' records. Each difference is within one preparation. No shared time zero is needed.

Assume a common transfer duration within each comparison. Let $q_3$ and $q_{38}$ be the spacings of the two consecutive source issues identified above. Subtracting the two arrival intervals cancels the transfer terms in the first trial. Adding the intervals cancels them in the second.

$$
X-Y=J-A-q_3,\qquad U+V=L-B-q_{38}.
$$

Thus **if the two issue separations agree and the two spacings agree**, then

$$
X=Y+U+V.
$$

In particular $X>Y$ because both $U$ and $V$ are strictly positive. This implication needs no numerical value for the common spacings or transfer time. The more general correction is $(J-A)-(L-B)+q_{38}-q_3$. The sign survives when its magnitude is less than $U+V$. The two equalities are additional physical premises to test.

## A common comparison that realizes the premises

The [three-purchase control](WATCHES.md) exposed a problem with evenly spacing all collector issues around the whole turn. Here only successive working issues have period $T$. Time the other issues within a group at spacing $q$. The following assumptions define one family on the records.

1. For the $n$th working payment use $A_n=nT$ at 19 and $B_n=nT-p$ at 40. Put $p=T/2-K$ for ordinary priority and $p=T/2+K$ for reversed priority. Subtract $T$ when 19 starts. The preparation identifies the starting sponsor. These are relative origins for comparing two periodic lists.
2. At each sponsor put its two collector issues at spacing $q$ inside its actual triple, with the working issue on door 2. A receipt after triple $n$ is at $n$'s working date plus $T/2$. Use ordinal zero for a receipt before the first triple.
3. Allow time $d$ from any issue to its matched receipt. At 8 or 23, count the working payments received from its sponsor. At count $n$ put its door 0 issue at the corresponding sponsor working date plus $T/2-d$. Place the other issues at spacing $q$ in door order relative to that slot, even if the group finishes without using door 0. Use the same rule on both sides. A missing payment creates no event.
4. At the four interior observers, break each consecutive issue run into groups of at most three, starting again after a receipt. Give successive issues in a group spacing $q$. Leave group start times free. The grouping is a readout assumption. In particular an uninterrupted run can cross a service boundary.

In the first trial $A=A_{82}$ and $J=B_{81}+T/2-d-2q$. In the second $B=B_{68}$ and $L=A_{67}+T/2-d-2q$. Hence $J-A=L-B=K-2q-d$ and

$$
X-Y=U+V=K-3q-d.
$$

With $T=6000$, $K=1000$ and $q=250$ comparison units the upper bound is **$d<250$**. The guess $d=q$ fits all 160 entries on the zero/one-grant panel. It fails on the second preparation, which would require $U+V=0$. The values of $T,K,q$ specify the test, with $T$ setting the unit. The records do not select those ratios.

## Reach and controls

[The grouped replay](groups.py) checks 6,356 settings, 5,626 distinct sets of eight signed words. These include the 160 new zero/one cases, the [intervention panels](../../../../../../../../experiments/tidal_shape/reply_area/three/echo/ring/pitch/transfer/list/click/arms/twins/exchange/INTERVENTION.md), the 160-turn exchange and the 448-turn purchases in the [earlier comparison](README.md). The panels overlap. One setting gives one set of local order inequalities and one equality for every matched transfer.

The **exact common range within this family is $0<d<T/24$**. The lower bound is the positive transfer assumption. For sufficiency the replay constructs weakly ordered assignments at $d=0$ and $250$ and a strictly ordered one at $100$ on every setting. Between either endpoint and the strict assignment, linear interpolation preserves every payment, every group spacing and every date constraint. Positive weight on the strict assignment gives strict local order. The upper limit comes from $U+V>0$, independently of the numerical solver.

| $d$ | $X$ | $Y$ | $U$ | $V$ | $X-Y=U+V$ |
|---:|---:|---:|---:|---:|---:|
| 100 | 3002 | 2852 | 1 | 149 | 150 |
| 200 | 3002 | 2952 | 1 | 49 | 50 |

These are example compatible assignments. The individual durations are free to vary within the inequalities. Moving just issue 120 at 3 and its matched receipt at 10 later by 150 in the first assignment gives equality. Moving them by 300 reverses the sign. The replay checks every order and matched delay again. This control drops one group spacing, holding the sponsor and relay dates fixed.

**Without premise 4**, [a second replay](service_times.py) fits both 100 and 200 with every sponsor date and every observer's intervals between receipts unchanged. Give each payment an unknown base date. An issue to a relay keeps its date and the relay receipt shifts by $+d$. Other working issues shift by $-d$ and their receipts keep their dates. Enforce both endpoints at once in the local order inequalities. Thus the interval between any two receipts at the same observer stays fixed, even as a prompt relay wait changes from 2800 to 2600. This extends the [earlier timing control](../../../../../../../../experiments/tidal_shape/reply_area/three/echo/ring/pitch/transfer/list/click/arms/twins/exchange/INTERVENTION.md#even-timing-all-arrivals-leaves-the-payment-delay-open) to a common service rule at the two relays.

A clock comparison that measures $X-Y$ independently could determine $d$ within the grouped family with $K$ and $q$ calibrated. The job prices do not supply that measurement. The result establishes neither a distance nor a gravitational contribution to a delay.

Run `python3 -IBS four.py` for the short comparison, `python3 -IBS service_times.py` and `python3 -IBS groups.py` for the two panels. With the model dependencies, `python -IB prices.py` repeats the purchases.
