# How long did 31 wait before answering 46?

**2a and 2b · OPH-09 and OW-27.** Observer 46 sends its 37th payment to 31. Observer 31 records the same six entries from arrival through reply on two [matched purchases](../README.md#can-matching-all-available-work-remove-the-difference). Yet the other buyers’ signed journals force a difference of **five direct response periods** between the two waits measured from intake close to intake close. This uses a repeatability assumption that can be confined to each purchase. The individual travel times still vary.

[First test](PLAN.md) · [Single purchase test](SINGLE.md) · [New records](books.json.gz) · [Independent comparison via 77](../ordering/README.md)

## What each observer can compare

Use [openings A and B](../../../../../../SOURCE.md) on bounded Level 202, seed 1477, q97, after 18[57]. Each book lists incoming and outgoing payments with a peer. Match the $j$th issue to the $j$th receipt in that direction. A **close** marks the end of a nonempty intake, before the next dispatch. After an observer holds its resident unit it must pay at the next service following a receipt. With no new grants, a run of incoming entries between issues therefore identifies one intake. The first one to three consecutive issues after it form the first dispatch, up to the next intake or the three-door capacity. Ignore earlier issues and any further issues in a long run. The first test also omits a leading block of receipts, since one may fill a vacancy.

Give each observer its own ordered dates. **Assume** comparable units and a positive interval $d_{uv}$ from a close at $u$ through a payment in its first dispatch to the associated close at $v$. Require this interval to repeat on the same directed contact within the stated calibration. It includes handling, transit and any further time to close. Define one direct response period $R=d_{46,31}+d_{31,46}$. There is no need to synchronize origins to compare two local spans.

Here is the [finite calculation](read.py). Join the two closes for each matched payment. Sum the directed link counts along a path, subtracting a count for a backwards traversal. Every closed path gives a row $c$ with $c\cdot d=0$. A spanning forest and its extra edges supply the rows. For a path $p$ let $m$ be its signed number of links and let $r$ count the two directions of the reference pair once each. Whenever $2p-mr$ lies in the row span, the interval is **exactly** $mR/2$ for every allowed calibration. Integer elimination checks this. For two arrivals at hidden 46 append each final link to the path to its sender and subtract. Require a connected comparison. Equal dates mean a common intake here.

A consistency witness exists. In the alternating service rule each retained handoff advances one service from the sender’s intake. Numbering successive services gives a unit solution, so closed paths must have signed length zero. This also proves that a nonzero sign orders the two intakes in the native journals. The reader sees no service numbers. The witness supplies neither an observer’s proper time nor a universal clock.

## What the journals fix

On the [first grid](../orders.json.gz) give 14 six units, 46 eight, 31 four and 50 eleven, with the other eight at seven. The first column below names the local observer. Square brackets give that observer’s receipt credit.

| Comparison | A | B |
|---|---:|---:|
| 46 sends to 31 after | 187 | 187 |
| 31 receives, then answers after | 204, 206 | 204, 206 |
| 46 receives the answer at | 190 | 189 |
| 31[204,206] in units of its purchase’s $R$ | 17 | 12 |
| 46 from close 187 through return close, in $R$ | 18 | 13 |

With all of 46 hidden, the ten calibrations below put payment 37 from 31 **nine periods after** payment 37 from 27 on A and **one before** on B. They leave the beginning of 31’s wait disconnected from its end. Exposing 46 through launch joins them. The gaps at 31 from 204 to 205 and 205 to 206 are $7+10$ and $6+6$. The single purchase calculation also recovers these gaps after the leading block refinement below.

### How much could be travel?

Identify each close with its final receipt and require strict order of entries and positive travel. All four marked intakes above have one receipt each. Each of the two dispatches has one issue. Let $h_{46},h_{31}$ be the times from the respective closes at 187 and 206 to issue. Each handling time plus the ensuing flight equals its directed $d$. For $N=17$ or $12$, the wait $W$ at 31 from arrival to dispatch, the time $T$ at 46 from issue to return and the two flights together $F$ obey

$$W=NR+h_{31},\qquad T=(N+1)R-h_{46},\qquad F=T-W.$$

Thus $N<W/R<T/R<N+1$. Both normalized wait and normalized elapsed time are larger on A by **strictly between four and six periods**. The comparison uses a separate unit on each purchase. A claim about seconds would need the ratio of those units.

The bound $0<F/R<1$ is sharp. In the unit witness place each intake’s last receipt at its close $t$ and earlier ones just before it, in order. Place the issues for that intake just after $t-1$ in sender order. Successive services of one sender are two steps apart. For the two selected solitary payments, put each issue at $t-f$ for any $0<f<1$. All receipt dates and every other issue stay fixed. Each flight now takes $f$, giving $F/R=f$. The [check](chart.py) verifies every local order and every delivery at 1% and 99%. Either ordering of total flight across the two purchases is possible. Dating both issues within their local gaps would distinguish these assignments. [Fixed flights alone](../../../flights/README.md) allow a different ambiguity.

## Test with 46 hidden

Calibrate on ten purchases, each opening at [all twelve grants of twelve](../orders.json.gz) and at [four equal pairs](../../fresh.json.gz) with 31 and 50 both at 4, 7, 8 or 10 and the rest at seven. Share $d$ across purchases. The 290 independent equations force a two-way period $R$ on 205 of the apparatus’s 400 internal links. One component contains 158 stations and 204 links, the other one pair. Subtract $R/2$ on each directed link. The [circuit check](chart.py) gives zero around all 47 independent circuits of the large component. Hence throughout it

$$d_{uv}=R/2+\phi_v-\phi_u.$$

Choose $\phi$ by summing the centered delays from any root. The one-way freedom here is a shift of each clock’s origin. This leaves silent gaps, other components and the handling split to be tested separately.

For the [32 new purchases](acquire.py) start at seven, transfer one from 71 to 29, and vary 31 and 50 independently over 4, 7, 9, 11 for each opening. Hide the opening, both varying grants and all entries at 46. Compare arrivals from different senders among 27, 31 and 71. Use the other signed books including later traffic. These are dependent, retrospective comparisons. Repeat with priority reversed at 46 and both service traversals. Only 46’s book can change.

| Ordinals at both senders | Pairs | Missing | No usable path endpoint | Disconnected | Certified and correct | Of those, same intake | Correct by ordinal alone on certified pairs |
|---|---:|---:|---:|---:|---:|---:|---:|
| 1–35 | 117,600 | 12,008 | 17,720 | 3,058 | 84,814 | 2,009 | 76,773 |
| 26–35 | 9,600 | 3,408 | 1,566 | 561 | 4,065 | 101 | 2,373 |

Exactly the common intakes reverse order under the priority change. For payment 37 from 27 versus 31, eight orders are certified, ten pairs missing, eight lack usable endpoints and six are disconnected. For request 37 to 31 there are eight absent requests and three unanswered. Of 21 completed, 18 waits between closes are determined with 46 hidden, nine positive. Showing 46 through launch fixes all 21 with these ten calibrations.

## Removing transfer between purchases

The [second test](single.py) reuses the panel and the contact dictionary. Derive the timing equations afresh on each purchase. Show 46 only through its first dispatch following payment 25 from 31. Among 9,600 late comparisons, 80 are partly visible, 3,372 missing, 1,559 lack usable endpoints, 557 are disconnected and 122 lack a proven ratio. All **3,910** calls agree at both priorities, including 101 common intakes. Ordering by ordinal gets 2,278 of these right.

For the wait test show 46 through launch instead. The registered rule fixes **18 of 21** waits. Two subsequent deductions on these same data complete the comparison.

1. Keep only the **last** receipt of a leading block as a close. Earlier receipts may have filled a vacancy. The last one dates the intake that initiated the following dispatch. This gives 20 of 21 and also fixes the earlier 4 and 11 examples.
2. On A at 9 and 4, the three neighbours leave two payments into 46 and two out after launch. Its resident unit and clearance fix the surplus there at zero just after launch. It must next pay 27 then 71 by the recorded cycle. Try arrivals from 27 then 31, or 31 then 27, separately or together in each order. Maximum absolute signed lengths of closed paths in the four spanning tests are 0, 2, 4, 2. Only **receive 27, pay 27, receive 31, pay 71** survives the alternating rule. It matches the withheld tail and fixes 24 periods to the close initiating reply 38.

Nine replies use the arrival intake itself. Two each wait 2, 3 or 4 periods and one each waits 7, 8, 9, 10, 20 or 24. A zero here still permits handling time.

## Two checks on physical interpretations

* On the 4 and 11 pair, 31 pays 14 before 46 in one dispatch and 46 before 14 in another. All four arrivals end their respective intakes. If individual flights also repeated on each directed link, the issue offsets $d_{uv}$ minus flight would have fixed order. This rules out that combination with strict entries and closes at final receipts.
* At 31 the seven successive gaps from credit 199 through 206 are $(5,1,1,5,1,7,10)$ on A and $(3,3,1,3,4,6,6)$ on B. The [single interval modular clock](../../../../../../../../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L2161-L2181) sends equal modular steps to optical dates fractional linear in $z^j$, $z>0$. Four such dates with gaps $a,b,c$ have cross ratio $(a+b)(b+c)/(ac)=z+2+1/z\ge4$, including the affine limit. The triples $(5,1,7)$ and $(3,1,3)$ give $48/35$ and $16/9$. Even independent relative gap errors up to 70% and 49% respectively keep the upper bound below four. Each receipt here is two signed entries after the previous one. This excludes jointly using equal credit or entry steps as modular increments and these closes as optical dates on that vacuum interval. Observer modular flow itself remains available.

Run `python3 -IBS read.py`, `python3 -IBS single.py` and `python3 -IBS chart.py`. For native comparison run `python3 -IB acquire.py` with NumPy and a C compiler. Physical ranging, a calibrated modular interval and a gravitational response remain open.
