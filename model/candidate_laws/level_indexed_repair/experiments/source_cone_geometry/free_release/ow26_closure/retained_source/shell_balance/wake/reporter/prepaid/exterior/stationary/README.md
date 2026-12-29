# Can the exterior records exclude a constant lapse?

Observer 20 identifies which site holds the work. At its first marked receipt from 23 it pays 23 on the B preparation and 115 on C. The [source and price checks](../README.md) fix the order of that reading and the later filling of the vacancy. We tested a further question. Could resting stations whose ideal clocks all advance at the same rate exchange every recorded ticket in this experiment?

**Yes.** One fixed set of station positions and one signal speed suffice for both source locations. The [reader](read.py) matches the mark on every issued ticket to its receipt, preserves all journal entries in order, and places the entire source preparation before the science batch. The eight funding preparations, their unmarked science controls and both simultaneous nine-grant controls pass.

| Three source grants | Science payments | Homes with science entries | Payments including formation | First science response at 20 |
|---|---:|---:|---:|---|
| B | 58 | 29 | 80 | 23 |
| C | 22 | 15 | 35 | 115 |

Admitting all nine grants together also fits the same chart. There are 80 payments on B and 35 on C, and the first response is 115 on both. With zero source grants the science readings fit 22 payments on either arm.

## The counterexample

Place the 45 addresses of the exterior roster at distinct positions 0 through 44 along a straight line in a flat 3+1 description. Each address labels a resting marker. For a ticket from position $x$ to $y$, use a direct signal at speed one. Order tickets consistently with every local book, give ticket $k$ the issue date $45k$, and let its arrival date be $45k+|y-x|$. Every arrival precedes the next ticket's issue. Each observer can wait before forwarding. Reading just the entries at each station gives its complete sequence of issues, receipts and marks. Counting receipts gives its local credit dates again.

The same construction also fits *unequal* ideal resting clock rates. Multiply the flat metric by a stationary positive factor $N(x)^2$, for example with $N(x)=1+(x/45)^2$ in chart units. This preserves the null flights and their endpoints. The proper duration between two events at a resting station is now $N(x)$ times their chart interval. Both descriptions therefore agree on the recorded tickets while giving different predictions for independent standard clocks at distinct positions. Observer 20’s rate relative to 16’s is 1 in the flat description and 2089/2061 in this second example.

The assigned dates give an existence proof. Each history may use its own waiting times. The construction preserves the recorded causal links and permits additional unobserved signals. Address spacing supplies no measured rod, side labels supply no measured bearing, and the proper duration between successive local receipts is free. No controlled body trajectory or fixed-volume entropy balance enters this construction. A calibrated clock-rate comparison, or independent source and moving-observer balances that force such a comparison, would test both descriptions. Counting payments and measuring the B/C job prices leave them distinguishable only by a further observation. The [finite interval test](INTERVALS.md) checks the stronger hypothesis of a constant proper duration per credit on named stations.

### A direct comparison that cancels the instrument rates

Suppose two portable clock standards A and B settle into reproducible proper periods at the two resting stations. A sends a train from the inner station, B counts its arrival span in its own cycles at the outer station, and the stations repeat in the same direction after exchanging the standards. The proper periods may be different. For complete emission periods and stationary signal travel, the received cycles per emitted cycle in the two trials are

$$R_1=\frac{P_A}{P_B}\frac{N_{\rm out}}{N_{\rm in}},\qquad
R_2=\frac{P_B}{P_A}\frac{N_{\rm out}}{N_{\rm in}}.$$

Thus $R_1R_2$ is the squared clock-rate ratio. After allowing for endpoint counting, transport drift and path delays, a product interval wholly above or below one would rule out equal rates. Repeat with the source moved and the report entrance fixed to test attribution to the source. In the archived B/C run, 16 and 20 count local payments. Their pages supply no transported period standard. The [independent shell test](../../../../../../../../BALANCES.md#how-much-evidence-would-rule-out-equal-clock-rates) gives a second way to exclude equal rates from a spatial survey and two opposed light-direction balances.

Run `python3 -ISB read.py` here to replay the source and price checks and verify both optical descriptions through their common null flights.

[Two consecutive echoes](circuit/README.md) test whether every missing paid path can be a geometric impossibility. [Two-way pulse intervals](exchange/README.md) provide an independent transmission in each direction while the source difference survives.
