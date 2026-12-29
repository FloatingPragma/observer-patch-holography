# Which clock reading would give the range?

On bounded Level 202 opening 1503/11, observer 26 asks 13 a question at credit 1966 and receives the answer at 1967. Observer 13 replies on credit 1976 in the ordinary experiment and on its arrival credit 1974 when it gets two local assist grants. Two stationary reconstructions fit the same payment records while giving different **distance ratios**. Even a perfect timing record at 47 and 26 could agree in these two reconstructions. A clock at 13 that times **from receiving the question to issuing its answer** could distinguish them. [Controlled prompt response and all twelve backgrounds](../../../../../../../../../../openwave/annihilation/radiation_work/late_report/source_work/clock_bridge/PROMPT.md) · [Work measurement on the same passage](../README.md)

| Reading or reconstructed quantity | First reconstruction | Second reconstruction |
| --- | ---: | ---: |
| Emission-to-return duration at 26 in the chosen chart, on either arm | 2,210 | 2,210 |
| Receipt-to-reply duration at 13 in the chosen chart, on either arm | 2,206 | 2,204 |
| Separation of 26 and 47 | 4 | 4 |
| Separation of 26 and 13 | 2 | 3 |
| Separation of 47 and 13 | 2 | 5 |

The time and length units in this table are freely chosen for the two examples, with light speed one. Both fits grant the extra hypothesis that every payment travels directly between stationary stations at exactly this speed. At 13, the number of intervening receipts falls from two to zero on the funded arm. In either fit, the time it takes 13 to reply can stay exactly the same across those two arms. At two assist grants the separate question-held trial gives silence. That is a control on whether the question caused a reply. [Native and archive checks](../../../../../../../../../../openwave/annihilation/radiation_work/late_report/source_work/clock_bridge/prompt.py)

## How all the other clocks can agree

Keep 26 at the origin and 47 at $(4,0,0)$. Put 13 at $(2,0,0)$ in one fit and $(0,3,0)$ in the other. Its three ordinary contact partners are 26, 4 and 24. Place 4 and 24 at $(18,12,18)/11$ and $(18,12,-18)/11$. All three contacts to 13 then have length two in the first fit and three in the second. The rest of the participating stations have distinct positions held fixed across fits. The stationary layout spans three spatial dimensions. The positions are choices for a counterexample. A bearing survey at the contacts would supply independent information.

For each recorded transfer, label its position in the ordinary sequence by an integer $i$. In the first fit assign arrival time $32i$. In the second, add one only for arrivals at 13. Assign each emission the arrival time less that contact's length, so that the signal follows a straight null path in the flat chart. The interval between successive scheduled arrivals exceeds every light travel time used here. Each local book therefore keeps its full ordering. For the prompt fork use the original transfer positions of the question and 13's three payments to 4, 24 and 26. Its published traffic at every participating station agrees byte for byte with those four selected transfers. The chart assignments witness compatibility. The sequence index provides no elapsed time for an OPH observer.

Moving arrivals on all three of 13's contacts one time unit later while lengthening the contacts by one leaves the emission times at their senders unchanged. For any reply from 13 a one-unit earlier emission gives the same arrival at its payee. Consequently, within each arm **every working observer other than 13 has exactly the same continuous physical send and receive dates in the two fitted charts**. At 13 all receipts move one unit later and all issues one unit earlier. Every receipt-to-receipt and issue-to-issue duration there still agrees. The mixed receipt-to-issue duration is shorter by two. This accounts for the complete round-trip time at 26 in both fits.

## The distinguishing measurement

If the direct light-leg hypothesis holds and $D$ is the true emission-to-return duration at 26, a separately calibrated bound $h_-\le H\le h_+$ on the response duration at 13 gives $c(D-h_+)/2\le d\le c(D-h_-)/2$. The durations must be in common units in the stationary frame. Clock origins can be independent. A calibrated measurement at 13 with uncertainty intervals that separate 2,206 from 2,204 would distinguish the two particular fits in the table. An independent limit on path length or direction could also exclude one. With only a speed ceiling and a lower bound on the turnaround, the corresponding upper bound on range still holds. The inverse-square acceleration, the source's active mass and the units of gravity remain open. [Conditional range budget](../RangeBudget.lean)

## A three-shell test for inverse-square attraction

For a prospective OW-26 experiment, independently weigh one source and keep locating its centre. At three shells around that source, use the *same* central transponder with the same physical turnaround. Calibrate the callers’ durations in common units. Release probes at rest with matched initial conditions and measure their **signed radial accelerations** from independently calibrated motion records. Require an inward acceleration at each shell before taking a square root. A source-off release checks acceleration due to the apparatus. The prompt experiment above establishes which payment depends on the question. It supplies no acceleration at these shells.

Suppose on the tested weak, stationary Newtonian domain that the round trips obey $D_i=\lambda r_i+H$ for true source-centred areal radii $r_i$ (the area of shell $i$ is $4\pi r_i^2$). Here $\lambda>0$ is common and $H$ is an independently stable turnaround in the callers’ time units. Direct reciprocal light travel in the Euclidean approximation gives $\lambda=2/c$. A radius-dependent light delay, changing source, or varying turnaround would require its own comparison. If the same source gives $a_i=k/r_i^2$, then $a_i^{-1/2}=(D_i-H)/(\lambda\sqrt{k})$. The first and last acceleration readings now predict a held middle reading at $D_1<D_2<D_3$:

$$
w=\frac{D_2-D_1}{D_3-D_1},\qquad
a_{2,\rm predicted}=
\left((1-w)a_1^{-1/2}+w a_3^{-1/2}\right)^{-2}.
$$

As an exact **instrument check**, choose radii 2, 5 and 8, $\lambda=1$, $H=5$ and $k=16$. The three round trips are 7, 10 and 13. Endpoint accelerations 4 and ¼ give a held prediction of **16/25**. An exponential decline with those same endpoints predicts **1** at the middle. These illustrative readings test the calculation. The shape test cancels both the common turnaround and the source strength, so it cannot measure $G$.

The remaining normalization test compares the measured positive slope $(a_3^{-1/2}-a_1^{-1/2})/(D_3-D_1)$ with $1/(\lambda\sqrt{G_\star M})$. It requires an independently predicted $G_\star$, source mass $M$ measured independently of these accelerations, and calibrated $\lambda$. An absolute radius anchor still matters even if the slope agrees. In the example, move the true radii to 1, 4 and 7 and the delay to 6. A shifted force $16/(r+1)^2$ now reproduces every time and acceleration, including the slope, while giving a different law in the true radii. A physical measurement of the turnaround or one source-centred areal radius can break this ambiguity. The motion, timing and source premises remain to be established together on the reference law.

Run `python3 -ISB replay.py`. The reader starts from the settled cut, verifies the source counters and inherited local prefixes at 26 and 13, and reconstructs all 35 earlier free releases. It fits 26,153 payments through the end of ordinary grant 36 and 25,454 through the funded prompt answer. Each completed release's final payment to the uninstrumented collector has no working receiver reading. The histories prior to the settled cut, local grant times, the later closing pilot and physical clocks between events are outside the timing certificate. The other assist settings are verified as controls in the original prompt reader. [Exact replay](replay.py)
