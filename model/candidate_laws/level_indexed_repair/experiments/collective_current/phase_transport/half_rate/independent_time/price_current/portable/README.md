# Two bills predict the direction and rate of two currents

**2a · OW-03 · Level-indexed repair v0.1.** Four buyers can predict the two signed currents reconstructed at U for eight later intakes on **all 96 passive openings**. The old three-buyer price predicts the rate on only 18. The new price measures when work is available. It gives the same information as two receipts in U's book.

[Predictions before purchase](PLAN.md) · [Native purchases](turns.json.gz) · [Acquisition](acquire.py) · [Independent check](check.py) · [Phase detector](../README.md)

## The measurement

Use the [96 passive releases](../../PASSIVE.md) on each of two bounded Level 202 patches, with both intake priorities. No new command or payment enters the original after release. U (65180) marks the ends of intakes containing payments from P (65157) and S (65171), in order P5, S5, P6, S6 and so on. P5 means the fifth payment by P to U. Two [signed loop currents](../../JOINT_CURRENT.md) A and B come from comparing 24 books at these marks.

At P5 and P6 take **separate copies**. On each, hold everyone else. Ask X (65176), C (65183), D (65178) and V (65166) in that order to pay three jobs each. After a refusal give one grant and retry. Call the bills $m_5,m_6$. The laboratory supplies the order and the stops. No buyer has to know the later currents or even the opening number. The two prices are sampled on different copies. Adding them gives no claim that the same capacity can be spent twice on one release.

Use the [earlier phase table](../README.md#fix-one-detector-on-a-reference-and-a-single-launch) unchanged. From the bills alone compute

$$
g=12-m_5-m_6,\qquad Z_{P_5}=(-1)^{6-m_5},\qquad Z_{n+1}=i^g Z_n .
$$

| P5 bill | P6 bill | Phase starting at P5 | Openings per panel |
|---:|---:|---|---:|
| 6 | 6 | $1,1,1,1$ | 37 |
| 6 | 5 | $1,i,-1,-i$ | 2 |
| 5 | 6 | $-1,-i,1,i$ | 3 |
| 5 | 5 | $-1,1,-1,1$ | 54 |

All four patterns repeat through S10. The four panels agree on all **4,608** phase values, including **3,072** at P7 through S10, after both purchases. A further retrospective check recovers even the raw current pairs. When $g>0$ read the real and imaginary parts of $Z$. When $g=0$ the raw pairs alternate $(1,1),(-1,-1)$.

We designed the job using existing [twelve-job bids](../../CLOCK_BILLS.md) and known free histories. The [plan](PLAN.md) was fixed in the working session before the new native purchases. These are new purchases on known preparations. Both placements and priorities repeat the same designs.

## Why the bills are comparable

Count spendable units above the resident from each opening balance plus receipts minus issues. At all 768 stops the buyers start with $(x,0,d,v)$, where $x\le3$, $d\le2$ and $v\le1$. Each complete turn pays every neighbour once. X pays C before C acts. C pays X and D. D pays C after C has finished. V has no contact inside the four. Hence the four bills and total are

$$
(3-x,\ 2,\ 2-d,\ 3-v),\qquad m=10-x-d-v .
$$

Every buyer returns to its own original door. They finish with spendable counts $(1,1,0,0)$. Eight payments leave the four, one on each outside link. Replacing eight units and retaining two requires at least $10-x-d-v$ grants with the outside held. The purchases attain that bound. Contact order, histories and initial doors can still differ across openings.

* **Repeat.** Repeating the purchase from this endpoint always costs eight. Giving V one grant in advance on a separate copy saves one refusal with all paid entries unchanged. Both controls pass at every stop.
* **Omit V.** Openings 63 and 94 both give individual X, C, D prices $(1,2,0)$ on both stops. V costs three twice on 63 and two twice on 94. The former has constant phase. The latter alternates.
* **Reuse the old job.** Run the original [X, D, C purchase](../../CAPTURE.md) unchanged. At P5 two minus its bill agrees with the observed phase step index on 18 of 96. Only seven of those matches leave all three unable to pay. Across openings the fixed C issue ordinal need not reach U. This job was calibrated on one opening with variable launch instructions.
* **Return to the launches.** Applying the full-turn balance formula to the [archived cuts](../../capture.json.gz) of all 48 bounded launches gives the same $g$ as the three-buyer saving and all twelve phases on each. These full-turn prices on the launches are deductions. The new mounted jobs are on the passive openings.

## Why the energy interpretation remains open

At each stop the seven local buyers together have six spendable units. C, H and Y have none. If U can pay $u$ jobs then $x+d+v=6-u$, so $m=4+u$. Here $u$ is one plus the bit recording whether C paid beside P. Consequently $g=4-u_5-u_6$. The new measurement prices the [redistribution of work between intakes](../../FIRST_JOB.md#do-the-two-frequencies-have-energies-in-the-same-ratio). It cannot by itself distinguish that explanation from a rest-energy clock.

The predictions use **marked intake closures**. A conversion to $\omega=\pi g/T$ requires a calibrated P interval $T$, midpoint S and a choice of continuous frequency. [Changing the clock](../../loop_dates/) changes the fit. No physical action unit, autonomous material standard or rest-energy identification follows here. The [longer signal and resting-purchase controls](../README.md#where-the-inference-stops) still apply.

## Replay

Run `python3 -IBS check.py` here. The standard-library reader checks every refusal, payer, receiver, door, source mark and price from each cut and its subsequent sale. It forms the prediction from the two bills before reading the later currents. [The archive](turns.json.gz) stores the placement, priority, opening and two cuts. Each cut stores the 166 prefix lengths in station order and the old, new, repeated and prepaid purchases. A purchase contains its refusal bits and appended book entries.

Run `python3 -IB acquire.py` in the native environment with NumPy to repeat the acquisition. It compares every prefix and the whole unprobed release with the [original 166 books](../../passive.json.gz), then checks the new archive byte for byte.
