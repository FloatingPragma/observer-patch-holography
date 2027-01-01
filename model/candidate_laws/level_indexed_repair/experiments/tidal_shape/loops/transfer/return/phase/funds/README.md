# How much work did the two senders receive?

**2a and 2b · OPH-09, OW-26 and OW-27.** Hide both senders’ books, the amounts given to them and even the combined amount. Observer 14 and observer 46 can weigh the grant to 31. Observers 73 and 77 can do the same for 50. They use only their own incoming payments and the counts those payments carry. These amounts are units of available work on this apparatus. Identifying inertial mass requires a further comparison.

## Two readers can certify a balance of zero

On the settled [q97 opening](../../../../SOURCE.md), each sender starts with one retained unit and receives a single grant $g$. One incoming payment buys one issue. At each service the sender spends up to three units and continues cycling through the same three doors. Between services it can receive at most three new payments. The opening credit and door order are known.

| Sender | Opening credit | Doors in order | Observed doors |
|---|---:|---|---|
| 31 | 100 | 14, 46, 50 | first and second |
| 50 | 67 | 73, 31, 77 | first and third |

A reader knows the sender's issue number $m=3(j-1)+d$ from its own $j$th delivery through door $d$. It keeps the largest sender count heard so far, including indirect reports. A **rise on a direct payment** gives the exact count at dispatch, since the incoming payment carries that count and the update takes the maximum. Subtract the opening count to get the earned receipts $h_m$. Ignore unchanged marks.

If two successive issues give increasing counts, service ended at the first issue. When its number $m$ is not divisible by three, some service through $m$ must have issued fewer than three. It spent everything available. From then on, even a full intake can be cleared in one service. Thus at this boundary

$$g=m-h_m.$$

At 50 the second door is hidden. Different exact counts at first and third within one triple still force an earlier incomplete service. At that or a later third issue, an increase to the following first certifies the boundary needed for the same subtraction.

Both grants were recovered in all [220 nominations](PLAN.md), 218 distinct. These comprised the original pair, 120 further transfers and 98 purchases varying the two amounts independently from four to ten on A and B. The two original purchases reappear in the grid. All 2,206 witnesses at 31 and 3,075 at 50 agreed. The earliest proof required at most 34 deliveries per monitored outlet for 31 and 19 for 50. There is no range assumption on $g$ in this argument.

## How long until 31 pays back?

When 46’s 37th issue reaches 31, record the arrival count $k$ and the close $b$ of the previous intake. After clearance the earlier issues number $D=g+b-100$. Thus the next payment to 46, the second door, first becomes affordable at

$$p=b+1+((1-D)\bmod 3).$$

It leaves at the close of the intake containing $p$, between $\max(k,p)$ and $p+2$. If the book ends below $p$ the reply cannot be paid. This last check requires the ending. Observer 31 could also count earlier issues directly to learn $D$. The comparison tests **independent** agreement with the recipients when that outgoing count is hidden.

| Comparison | No request | Below funding | Replies | Sent at first predicted count | Constant waits 0, 1, 2 | Grant seven | Treat arrival as first in intake |
|---|---:|---:|---:|---:|---|---:|---:|
| Earlier 220 | 93 | 39 | 88 | 88 | 17, 18, 53 | 20 | 87 |
| [Reserved 98](WAIT_PLAN.md) | 38 | 4 | 56 | 55 | 4, 13, 39 | 21 | 53 |
| Other contacts after the witness in those 38 | — | 22 | 632 | 432 | 137, 312, 154 | 299 | 353 |

All completed replies met the interval bound, including the secondary comparisons. The 98 new purchases restored 14 and 46 to seven each. The witnesses precede all 127 and 60 respective requests in causal order. The records are compared on matched copies. Earlier events in this order need not convey the whole proof to one reader.

**One missed prediction.** On A with ten at 31, six or seven at 50, both give $b=201,k=202,p=203$. With six, 31 heard from 50 at 201 and paid back at 203. With seven it heard from 46 at 201, then from 14 and 50 together at 203 and 204. It paid back at 204. The [four-reader experiment](forecast/README.md) predicts both cases without using the arrival count.

**A retrospective control.** At 31 the first departure from the repeating incoming order 14, 46, 50 among 39 receipts was at 12, 21, 24, 30, 33, 39 or absent for grants four through ten at 50 on the two grids. This shortcut failed on ten of the other transfers. Distinguishing payer 50 at receipt 29 when the first break was 21 fixes those cases in the same sample. The proof from rising marks uses none of this pattern.

Run `python3 -IBS read.py` for [settlement, marks and scoring](read.py). With NumPy and a C compiler run `python3 -IB acquire.py` and `python3 -IB fresh.py` for [four registrations](acquire.py) and [two at the new loading](fresh.py) in both traversals. The records are [signed books](books.json.gz), [passive marks](marks.json.gz), [earlier transfers](../phase.json.gz) and [reserved orders](fresh.json.gz).
