# Who reaches 52 first?

**2b · OPH-09, OW-26 and OW-27.** When 18 records receipt 56, give 52 a fresh supply. Observer 52 will pay three times and hear from **33 before 35**. Observer 79 will hear that 52 has reached credit **34**. These predictions passed on all nine new settings. One more comparison, at 35, orders the two radar returns under an explicit response assumption. Neither a common time zero nor a reading of elapsed time from the simulator is needed.

[New releases](earlier.json.gz) · [Optical replay](optical.py) · [Funded clocks](full.py) · [Smaller grants](SMALL.md) · [Earlier reports](../RECEIPTS.md)

## The comparison

Use level-indexed repair v0.1, bounded Level 202, seed 1477. Take the [settled openings](../RADAR.md) A (3,3,0,0,0), B (4,1,1,0,0) and the routed control C (4,0,1,0,1). Give 52 one unit before alternating any purchases at 7 and 20. It starts with 34 receipts and 34 issues and pays 35. Each observer counts its own receipts. Put a further 15, 24 or 36 units at 52 on separate copies, changing only the cut at which the apparatus admits them.

| Trigger for the extra grant | First new entries at 52 | First news of 52 at 79 |
|---|---|---:|
| 18 receives its 56th payment | pay 35, pay 33, pay 79, pay 35, receive from 33, receive from 35 | 34 |
| 35 receives its 39th payment | pay 35, receive from 35, pay 33, pay 79, pay 35, receive from 33 | 35 |

The two grants enter at the **same local cut** at 52, with 34 receipts and 35 issues. Stock immediately after admission is $1+n$ in both. The trigger is an experimental instruction on copies. It supplies no evidence of instantaneous communication from 18 or 35 to 52.

In the first row, 35 receives from 18 at credit 39, then from 52 at credit 40, then pays 52. Registered with 35, observer 52 reads 36 and then 40 on its own receipts 35 and 36. The second row has the same first receipt at 35 and it pays 52 before hearing from 52 again. Matching directed tickets distinguishes the two trips to 35. All three predictions in the first row were chosen before obtaining those releases. The additional comparison at 35 and the replay through clearance use the resulting books.

## What the two orders imply

Consider a stationary timing account with nondecreasing dates in each book. Write $d_{ij}>0$ for a directed flight and $r_i$ for the wait from the **first** incoming payment to the next issue at a ready receiver $i$. Assume a second intake before that issue leaves the response date unchanged. In this comparison 33 and 35 both pay 52 first. Let $X_i=d_{52,i}+r_i+d_{i,52}$ be the round trip for an isolated payment under those conditions.

For the 18 trigger, let $u,w$ date 52's issues to 33 and 35 in the triple and let $q$ date 35's receipt from 18. The record at 35 gives the first inequality below. The record at 52 gives the second.

$$
 q\le w+d_{52,35},\qquad
 u+X_{33}\le q+r_{35}+d_{35,52}.
$$

Hence **$X_{33}\le X_{35}+(w-u)$**. For simultaneous issues this predicts which round trip can be longer. Any offset of 35's clock cancels when the two inequalities are combined using a consistent conversion of units. The result allows unequal directed delays. It bounds return time including handling. A distance comparison requires an independent handling calibration.

If all flights cost $f$ and all three responders 18, 33 and 35 promptly answer after $r$, the triples with $w=u$ force equality in **both** observations. At 35 the two inputs tie and at 52 the two returns tie. Installed priority puts 18 first at 35 and 33 first at 52. With $t$ the date of 18's receipt 56, $q=t+r+f=u+f$, so $u-t=r$. Yet when the apparatus grants after 35's receipt 39, 52 hears back from 35 before paying 33. The corresponding delay from that trigger must be at least $r+f$. No one fixed delay from both remote triggers can fit. Separate trigger delays, or an opportunity to spend once per cycle, can fit. A receiver restarting its wait on every new input also changes the inference. A record of a tie in optical dates can still order the two entries.

**Even separated issues give a test.** Write $L_{18},L_{35}$ for the two delays from the external trigger receipt to the issue to 33. Assume that 18 answers its receipt 56 after $r_{18}$ and that the response and return from 35 transfer between the two experiments. The order at 52 on the 18 trigger gives $L_{18}+X_{33}\le r_{18}+d_{18,35}+r_{35}+d_{35,52}$. On the 35 trigger it gives $L_{35}\ge r_{35}+d_{35,52}$. Subtract to obtain

$$
 L_{35}-L_{18}\ge X_{33}-r_{18}-d_{18,35}.
$$

For equal flights $f$ and $r_{18}=r_{33}$ the difference is at least **one flight**, even if the three issues have distinct dates. This excludes constant effective latency on those assumptions. It allows a common delivery cost followed by different waits for eligibility.

## Can five issues serve as a clock?

In the [36 full-reserve releases](full.json.gz) give 52 the extra supply after 35's receipt 39, at 52's receipt 35, just after 52's next issue, or split it as twelve at receipt 35 and the rest at 36. All use the same three amounts and openings. The first, second and split settings give identical signed books and carried reports through clearance at fixed amount and opening. Only the grant after that next issue changes the order below.

Call issues 36, 37 and 38 at 52 $U,V,W$. They go to 33, 79 and 35. Primes repeat those doors. Brackets denote receipts on 52's clock.

| Supply | After receipt 35 |
|---|---|
| In time for the whole first triple | U V W [36] U′ V′ W′ [37] U″ |
| After U | U [36] V W U′ V′ W′ U″ [37] V″ |

From V through U″ the stock never falls below **11**, including intermediate spends. Each issue belongs to a full triple. The unsplit cases need no further grant during that interval. V starts the trip $52\to79\to110\to79\to52$ ending at receipt 37. In both cases 79 hears from 52 again before the answer from 110. Its signed prefix is 31352 and 110's is 32. Registered together, 79 sees 11, 11, 12 and 110 first sees 20. Observer 52 sees 19, 19, 22 from 79. A different registration can distinguish the cases. At 79 the first news of 52 is 35 versus 36, as it also is at 35 on credit 40.

If that echo has the same duration $Y$ and issue versus receipt order is strict, five equally timed issue gaps from V through U″ are impossible. The echo ends **inside** that interval in the first row and **after** it in the second. Equal echo duration is a testable assumption even with the matched responder words. The different reports of 52 allow other clocks.

For a common period $T$, put three issues at offsets $0,a,a+b$ with $a,b\ge0$ and wrap gap $c=T-a-b$. In the second row U starts alone, V opens the next period. Write $X$ for the time from U to receipt 36. The displayed orders require

$$
 a+b<X<T,\qquad T+a+b<Y<2T-a.
$$

Indeed V to U″ costs $2T-a$ in the first row and $T+a+b$ in the second. Thus $c>a$. With ties between an issue and a return the corresponding strict bounds weaken. The [strict example](full.py) with $(a,b,T,X,Y)=(2,2,12,8,18)$ extends to all 41,168 internal payments on these 36 releases. It dates unspecified steps in causal order and supplies no universal flight law.

## Transfer of the optical rule

Use the [timing prescription from 1486](../../../../../../../../../../../../../../../../../../../../../../../../experiments/tidal_shape/reply_area/three/echo/ring/pitch/transfer/list/click/arms/twins/exchange/PREDICTION.md), with a new contact graph and opening. Give each flight and each response one unit. After emitting, wait at least four units before emitting again. Send up to three in door order, keeping one. Order simultaneous receipts by local priority. Set 52's first issue at zero. A local grant after a receipt joins at that intake, one just after an issue waits through recovery. For a remote grant add the hypothesis that 52 can spend it at its next multiple of four. Dates on that cycle are assigned by the account. Its definition needs the grant trigger and the settled records, with the same loaded layers and doors used in the [opening calculation](../radar.py).

Here $a=b=0$, $T=4$, $X=3$, $Y=7$. At V+1, 79 receives and pays 110 at V+2. At V+3, 110 receives and pays back at V+4. That return and V′ reach 79 together at V+5. It enters 52 first, pays 52 at V+6, exactly four after its first issue, and 52 receives at V+7. There is no additional lost turn. On the unassisted release, 52's successive receipt gaps are 4 and 8 in this account. They are one each by receipt count.

The cycle predicts the new 18-triggered orders. Waiting for the next ordinary intake misses the three early issues. Adding two units for remote delivery and one for response puts 35 first at 52 instead. A delay of one fails on the 35 trigger. Using delays of one from 18 and three from 35 reproduces the cycle on both, leaving their interpretation open.

The [replay](optical.py) computes every signed book from the openings and instructions. It matches each payment by its directed ordinal, propagates the latest registered credits and compares every report. All **94,367** internal payments and **23,046** reports match on 150 settings, counting each setting once including routed controls. Of these, 10,292 payments belong to the nine new settings. Service orders and passive copies check invariance. They do not enlarge the sample.

This tests an overlap between local payment predictions and a macroscopic timing account. The signed contacts alone do not identify a quantum field, propagation in a surveyed 3+1D geometry or the response to stress. A direct isolated return via 35 with the same door and readiness, plus independent control of handling and the spread of the three issues, would test the inferred comparison. Neither a clock in seconds nor a gravitational strength has been inferred.

## What would distinguish flight from handling?

Fix any common positive flight $f$ and response $r$, and put $h=f+r$. Keep the period $2h$. At fixed $h$ **every split gives identical signed books and registered reports** on all 150 settings. The argument follows the [optical replay](optical.py) and excludes the deliberately changed fixed-lag controls.

In its unit convention every issue has an even date $2j$ and every receipt an odd date $2j+1$. Send these dates to $jh$ and $jh+f$ respectively. The transformation preserves strict order and ties. The initial purchase is still at zero. An issue reaches its destination after $f$, its receiver is eligible to answer after $r$ subject to recovery, and a recovery deadline advances by $2h$. The maximum of the two deadlines therefore transfers. A remote grant is eligible at the same next cycle boundary. Local grants follow exactly the same receipts and issues. Induction over events now gives the same choices, credits and carried reports through clearance. The replay checks the parities and each directed flight.

For the full triples the two echo times are $2f+r$ and $4f+3r$. The corresponding returns both precede their next cycle boundary by $r$. The trigger delays are $r$ from 18 and $f+2r$ from 35. Their difference is $h$ for every split. The bound of one flight cannot pick a split. A separately calibrated clock at 52 comparing the time from U to its return from 33 with one full period would predict $(2f+r)/(2h)$. For $f/h=1/4$ or $3/4$ the ratios are $5/8$ or $7/8$. Counting the entries between those events gives the same answer in both cases. This is the missing comparison for this family.

## Replay

Run `python3 -IBS read.py`, `python3 -IBS prices.py`, `python3 -IBS full.py` and `python3 -IBS optical.py` here. For independent native repeats use `python -IB acquire.py`, `python -IB full_native.py` and `python -IB earlier_native.py` in the reference environment. These repeat the two service orders, the ordinary books and the separate registrations. The full and earlier series use 52 with 33, 79 and 35 in turn, and 110 with 79.
