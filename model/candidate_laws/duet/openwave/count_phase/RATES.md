# Can extra work change the relative rate of two settled clocks?

**In native Duet on L0, all settled ready clocks share the same factor from transferable work.** At fixed local clock types, the ratio between two homes is independent of the amount and initial distribution of that work. A home can still tell when it is carrying a half. These statements concern the clock that accumulated the [measured phase](README.md) under a guided stop. Its identification with proper time is open. The final law has not been found.

[Comparison fixed before splitting the records](MEETINGS.md) · [Reader](meetings.py) · [Checks](test_records.py) · [Gravity question](../GRAVITY.md)

## 2b · Observer comparison

### A common meeting supplies the endpoints

Take any two homes $i,j$ that share a load contact. Start on one such question. Each counts its own ready answers on **all** its questions up through the $m$th subsequent meeting of that pair on a load contact. Include approvals with waiting partners and both answers on the closing contact. Denote the two counts by $N_i(m),N_j(m)$. They need agree only on the two endpoint records. Every pair of neighbours has infinitely many such meetings almost surely under the native free lottery.

Assume all loads are single, the signed edge pattern has no releasable face, the number $H$ of spares in halves is finite, and the hands at the two homes belong to the persistent blocks $s_i,s_j\in\{T,D\}$. This includes the histories [after cancellation](LISTENERS.md). Condition on any full sector pattern. Use $a_s$ and $B(H)$ from the [stationary calculation](LISTENERS.md#a-reading-using-just-ticks-and-receipts). Then almost surely

$$
 \lim_{m\to\infty}\frac{N_i(m)}{N_j(m)}
 =\frac{a_{s_i} B(H)}{a_{s_j} B(H)}
 =\frac{a_{s_i}}{a_{s_j}} .
$$

Indeed each home appears on a fraction $11/80$ of proposals by the ordinary law of large numbers. Its approval fraction on that personal list tends to $a_s B(H)$ by the [one-history proof](../OUTSIDE_WORK.md#2a--why-one-history-gives-the-frequency). Both limits hold on the same history and hence along the common meeting subsequence. The denominator grows without bound. Removing any finite opening changes neither limit. Proposal numbers enter the proof alone. A sector mixture gives a mixture of these conclusions. Changing a preparation can change which sectors survive.

The same argument permits any unbounded subsequence of shared questions, even if selected by the answers. Keep all intermediate ticks. Multiplication along a contact path cancels every intermediate factor, so every circuit has limiting product one. Each home can calibrate $a_s$ by its answers on load questions at the floor price, which has positive limiting frequency at every finite $H$. Two clocks divided by their own floor calibrations give limiting ratio **one**. A calibration made anew in the presence of a source could hide a real response. Here even the *raw* ratio is unchanged when only $H$, its placement, the stable edges or third-party sectors change at fixed endpoint sectors. A different free lottery, moving clocks, transient signals and ordered return times are outside this conclusion.

### How far can a single answer reach?

Fix $H$ and the stable edges. Compare two sector patterns differing at just one home $b$. On each question at $j$, let the clock increment be any fixed bounded function of that one contact. It can use the names and setting, the local loads, signed edges, incoming and outgoing balances, reply bits and outcome. Omit history, prior version counts, time stamps and hidden hand data.

If no such contact includes $b$, the entire limiting histogram agrees for the two patterns. To see this, condition the stationary weight **before** an offer on its selected participants. The offer is independent of the incoming registers. The reserve marginal is the same uniform composition marginal in both cases. Tracing the product of normalized hand weights outside those participants removes the changed block with factor one. The local instrument on the participants is identical, so each possible packet has the same probability. Apply the bounded single-history argument to its indicator. The alphabet is finite at fixed $H$. This proves simultaneous agreement of all these limiting averages and of their ratios with positive limiting denominator.

Each L0 home shares a pair with three others. Including five-home contacts brings the total to nine. Thus ten other homes lie outside the support of even the full one-contact histogram. The [check](test_records.py) enumerates every participant list of the native rule. Within the nine, [payments](LISTENERS.md) can distinguish a change that the listener's own mean readiness misses. Beyond them [ordered returns](../radar/LOCATE.md) can still reveal a distant hand. Matching one-contact histograms does not match sequences or fluctuations.

## 2a · Observer measurements and effective fields

### A finite comparison with the source in the meeting

Use the eight [free one-half histories](../HOLDER_RATE.md) with upper hands, blank edges and initially single loads. A different reading asks what happens **while** the half is present. Every participant increments a local balance from the announced opening and its own payments. At each five-home question, match the five reports by their local versions. If one holds the half, two of the other four have a direct load contact with that holder. The other two do not. Each list of direct partners comes from the load records. These classes describe who can meet. Neither class has an assigned physical radius.

All five answers count, including refusals. The archive order is reversed before forming local lists. The supplied prices and cumulative tick counts stay hidden. A separate count with the recorded prices and native graph gives exactly the same integers.

| Stop rule | Opening holder | Meetings | Holder ticks | Direct partners' ticks | Other two ticks |
| --- | ---: | ---: | ---: | ---: | ---: |
| 96 payments | 0 | 1,568 | 1,485 | 3,074 | 3,070 |
| 96 payments | 13 | 1,371 | 1,297 | 2,679 | 2,672 |
| 96 payments | 5 | 1,358 | 1,292 | 2,642 | 2,642 |
| 96 payments | 19 | 1,487 | 1,402 | 2,888 | 2,907 |
| 400 holder approvals on reserve questions | 0 | 2,788 | 2,622 | 5,445 | 5,441 |
| Same | 13 | 2,557 | 2,428 | 4,981 | 5,001 |
| Same | 5 | 2,492 | 2,370 | 4,883 | 4,880 |
| Same | 19 | 2,764 | 2,609 | 5,401 | 5,421 |
| **Total** | | **16,385** | **15,505** | **31,993** | **32,034** |

The upper block has one score. Quiet turns leave it in that block. No face can release work here. Conditional on the offers and reserve replies, the identity of the holder at every face and the stopping point are fixed. The face replies are independent Bernoulli readings under this law, including replies within a face. If $d$ is the upper floor rate, the conditional rates are $d e^{-1/32}, d, d$. Simultaneous 99% Clopper–Pearson intervals for the three rates use tail probability $0.01/6$ each. Taking the smallest numerator with the largest denominator and conversely gives these bounds, rounded outwards.

| Rate ratio | From the replies | Simultaneous bounds | Predicted by the native rule |
| --- | ---: | ---: | ---: |
| Direct partners / other two | 0.99872 | 0.99372 to 1.00375 | 1 |
| Holder / four others | 0.96865 | 0.96083 to 0.97635 | 0.96923 |

Independently the [four return streams](README.md#how-much-does-one-half-change-a-separate-hand) give $e^{-b/2}=0.96947$ for the second ratio. The eight free histories overlap with the separate price check in that report. They count once. The bounds assume common probabilities within each class and the stated conditional independence. They need not cover an alternative with correlated replies.

**Consequence for gravity.** The home carrying the half responds. Between the two empty classes the native rule predicts exactly zero contrast, even at finite sample size in conditional expectation per answer. A static differential rate between fixed ready clocks cannot be obtained by increasing this budget or by moving a third hand alone. A change of local sector, a different comparison such as a return signal, or a new coupling would have to supply it. Neither this restriction nor the positive response identifies a gravitational mass, excludes all gravity in Duet, or establishes a universal proper time.
