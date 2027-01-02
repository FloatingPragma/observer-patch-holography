# Ten payments expose a difference that twelve erase

**2a · OW-03 and OW-30 · 2 January 2027.** Four workers need **four grants** to complete ten payments on either uniform launch and **five** on either alternating launch. Give the two buyers one more job each. The total becomes **six** on all four. A joint purchase measures a difference between preparations that the [sum of three local bills](../WORK.md) cannot recover. The fifth grant covers an early shortage.

[First forecast](PLAN.md) · [Extension forecast](EXTEND.md) · [Native purchases](bids.json.gz) · [Longer orders](extension.json.gz) · [Acquisition](acquire.py) · [Reader](read.py)

## The appointment and the job

Keep the [two-clock experiment](../../../independent_time/README.md) on bounded Level 202, descending priority. The three readers 65266, 65180 and 64128 take the first or opposite launch, f or o. On the ordinary release U = 65180 counts payments from 65157. At each P1 through P6 take a copy immediately after the service delivering that payment. The laboratory supplies this stop. Only U's receipt identifies the appointment. The observers need no common time origin.

On one copy suspend ordinary service. Complete two payments at 65163, then two at 65155, three at 65252 and three at 65176. Only the requested worker can pay. Try each job and on refusal give its sender one grant and retry immediately. The workers use their ordinary doors. Count every grant and compare the signed entries at both ends. The first two workers are suppliers, the others buyers. Each buyer makes a full turn, paying each neighbour once. The suppliers' recipients can vary.

| Launch | Grants from P1 to P6, on separate copies | Grants after a fourth payment per buyer |
|---|---|---|
| fff, ooo | 4, 4, 4, 4, 4, 4 | 6 throughout |
| ofo, fof | 5, 5, 5, 5, 5, 5 | 6 throughout |
| off, oof | 5, 4, 5, 4, 5, 4 | 7, 5, 7, 5, 7, 5 |
| ffo, foo | 4, 5, 4, 5, 4, 5 | 5, 7, 5, 7, 5, 7 |

The eight launches, six stops and two scans give 96 comparisons per order. Both scans agree. We chose the task using earlier free histories and fixed the forecasts locally before each set of new purchases. The longer purchase repeats the first ten payments and continues on that same copy. Its first ten bids and all their signed entries agree with the shorter purchase. Native acquisition also reproduces each untouched continuation through clearance.

## Why the price crosses the two arms

At odd k put $x,y,z$ equal to one for o and zero for f, in left, centre, right order. At even k complement all three. The reader reconstructs the available amounts and next doors from opening balances, receipts and cyclic issues at the cut.

| Worker | Spendable | Next door, from zero | Contact that matters |
|---|---:|---:|---|
| 65163 | 0 | $y$ | Door 2 pays 65252 |
| 65155 | 0 | $1+z$ | Door 0 pays 65176 |
| 65252 | $3-x$ | 2 | Pays 65163 once in a full turn |
| 65176 | $3-y$ | 1 | Pays 65155 once in a full turn |

Neither supplier receives from the other. The first four jobs therefore require four grants. They deliver $y$ payments to the first buyer and $z$ to the second. The buyers cannot pay one another. Covering each shortfall is both necessary and sufficient for the prescribed order. The minimum bill is

$$
W=4+x(1-y)+y(1-z).
$$

The two alternating prices sum to ten at any one mark. The two uniform prices sum to eight. Every sum of independent functions of the three local price histories gives equality here. The joint price breaks it because a grant spent by one worker can meet another worker's need.

Three controls delimit this conclusion.

* Ask each supplier for a full turn first. Both buyers receive once. All 96 bills equal six.
* Do the original buyers' jobs first. They cost $x+y$ and return one payment to each supplier. The total becomes $2+x+y$, restoring equality of the two sums.
* After the original ten jobs the buyers have $(1-x)y$ and $(1-y)z$ spare. Their extra jobs do not pay each other. The total is $6+x-z$. The earlier difference disappears on the uniform and alternating preparations.

The [least-action argument](../../../independent_time/CROSSED.md) compares completed counts after clearance at fixed funding. Here the observers buy an ordered prefix, vary funding on refusal and stop before clearance. The experiment measures how much working capital these orders require.

## Check the proposed energy scale

Let $h$ count disagreements between adjacent launch letters. Complementing the three bits at the next appointment gives $W_k+W_{k+1}=8+h$. This compares different copies. Their mean bills are $4,4.5,5$ for $h=0,1,2$. The [fitted wave frequencies](../FIT.md) in units of $\pi/T$ are $1,5,7$. No common affine conversion of mean grants into energy can give those ratios since $1+7\ne 2\cdot5$. More generally an affine energy at these three equally spaced bills has $E_2^2-2E_1^2+E_0^2=2(E_1-E_0)^2$. A common massive dispersion with squared wave number proportional to $h$ and energy proportional to frequency requires the left side to vanish. Positive speed and a nonzero wave number step preclude $E_1=E_0$.

The fitted **squared** frequencies equal $1+24h$. Converting the bill into that quantity uses the fitted calibration. The price does not establish an independently weighed excitation, a frequency branch or free propagation.

Run **python3 -IBS read.py** here to verify the books and all 384 purchases. Run **python3 -IB acquire.py** in the native environment to compare both decompressed archives byte for byte.
