# Can home 0 recover a missing interval?

**Janus Scatter · echo experiment · 2b.** Even if every home commits immediately, knowing every commitment time except one can leave a whole interval for the missing reading. A comparison of two independent returns would distinguish two examples. This is a calculation on rival readings of the [contact chart](RETURN.md). The echo books contain neither those times nor the extra comparison. The final law remains open.

[Exact certificate](barrier.py) · [Independent check by summing walks](test_barrier.py)

## What information survives a commitment?

In the [settlement rule](../../janus_exchange/law.py) a home waits for all three preceding words, records them in contact order and commits the next entry. Fix the opening, local tapes and controller. At each entry the preceding words determine all new readings given those tapes. The same holds for forwarded openings and the last receipt. By induction the books agree for every delivery schedule that respects the dependencies. The argument treats the local page service as atomic and concerns the relays **between** entries.

Give a proposed reconstruction more information than the books contain. Grant simultaneous openings, a common unit, a fixed reciprocal delay $w_{ij}$ on each contact, immediate dispatch and zero processing time. There is no discretionary wait. Grant the local order of the three arrivals including ties at every entry and every home. Finally disclose every commitment time except the third at home 0. These grants describe a test of identifiability. The observers have no global clock in the law.

The proposed times obey
$$
T_i(0)=0,\qquad T_i(r+1)=\max_{j\sim i}(T_j(r)+w_{ij}).
$$

## The exact range on both charts

Take the three paths from home 0 in slot order and set the successive delays as follows. Every other link costs 510. Take $650<b<700$.

| Slot | 20 homes | 80 homes | Delays |
| ---: | --- | --- | --- |
| 0 | 0, 1, 3, 10, 16, 19 | 0, 4, 12, 15, 13, 41 | $b$, 940, 940, 940, 1000 |
| 1 | 0, 5, 7, 14, 17 | 0, 3, 1, 20, 28 | 840, 840, 840, 1000 |
| 2 | 0, 2, 8 | 0, 8, 11 | 530, 1000 |

Every direct link is strictly shorter than any detour. The increment of every commitment is at most 1000 by induction. A word from the next entry must travel out and back from the preceding commitment and so takes at least 1020. The order within each entry therefore gives the entire local arrival order.

| Entry at home 0 | Slot 0 | Slot 1 | Slot 2 |
| ---: | ---: | ---: | ---: |
| 1 | $b$ | 840 | 530 |
| 2 | $b+940$ | 1680 | 1530 |
| 3 | $b+1880$ | 2520 | 2530 |
| 4 | $b+2820$ | 3520 | 3530 |

**Necessity.** Allow all the delays to vary subject to the disclosed data. Slots 1 and 2 finish last at entries 1 and 4 respectively. Subtract the known times of dispatch to recover 840 and 530. Slot 0 finishes after slot 2 at entry 3, hence $T_0(3)>2530$. At entry 4 slot 0 arrives before slot 1, so its delay is below $3520-2820=700$. Its dispatch at entry 3 was at 1880, giving $T_0(3)<2580$.

**Sufficiency.** The certificate runs the two integer endpoints 650 and 700. For each pair of arrivals in every triple the differences at the two endpoints have product at least zero. Consequently one slot attains the maximum at both ends. Starting at the openings, linear interpolation therefore gives the exact recurrence throughout the segment. The order including ties is constant on its interior. All commitment times agree between endpoints except $T_0(3)$. The entire time vector advances by 1000 between entries 4 and 5 on 20 homes and between 7 and 8 on 80. The recurrence commutes with adding a constant, so the certificate covers every later receipt as well.

Thus the sharp interval is $(2530,2580)$. For example, 671 and 673 give 2551 and 2553. The ambiguity survives disclosure of the other observers' clocks, including their third commitments. It changes both adjacent intervals at home 0. Every phase, turn and recorded return is the same. For this pair the test even checks the order of arrivals across homes through the final receipt. The sharp interval above grants only the local orders.

## One comparison that would help

At home 0 start two tagged signals together. Suppose each endpoint reflects immediately, each repeat uses the same link delay, and home 0 can compare returns **before** waiting for the other slots. Five round trips on slot 0 beat four on slot 1 for 671 and lose for 673. In units of half the round trip, $3355<3360<3365$. No comparison of two such signals on the three links at home 0 with at most four round trips each separates this pair, even allowing ties.

More generally, count the returns on slot 1 by the $k$th return on slot 0, including a tie. A count $j$ implies $j/k\le b/840<(j+1)/k$. This identifies a ratio to within $1/k$ under the stated assumptions. The present service commits a batch before sending again. It cannot perform that race. Even an added race would need separate evidence of prompt reflection and stable delays before it could calibrate a clock.
