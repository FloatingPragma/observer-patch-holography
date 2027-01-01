# Can observer 8 predict the rhythm after a change at the far end?

**2a and 2b.** Yes, for this pair of funded preparations. Observer 8 can predict which frequency will give the strongest contrast between its left and right receipts. The same rule fails on some of the same records when 8 throws away the sign.

[Forecast before the new runs](PLAN.md) · [New books](free.json.gz) · [Earlier books](../books.json.gz) · [Native acquisition](acquire.py) · [Check](check.py)

[Replay the comparison](https://ldc.floatingpragma.ai/?view=openwave&experiment=signed-rhythm)

## One observer, two preparations

Use the [two paths and sponsor](../README.md#what-8-sees) on Level 2 and bounded Level 202. Give each worker one resident and the sponsor 3,000 extra units. On the second copy a worker can return payments through the far terminal’s spare door. Keep the opening doors of all common workers fixed. No further grants.

Each mark is an intake close at 8 with one sponsor receipt. Read $D=L-R$ from the other two channels. From mark 65 the two counts repeat every 40 marks on the first copy and 51 on the second, through mark 960 in all 32 new releases. This includes 22,528 pairs of channel readings beyond the 256 marks used in discovery. The sponsor can pay every visit through this test.

Take the largest nonconstant Fourier power of the first 40 signed readings, at bin $k$. Predict the leading bin on the changed copy by rounding $51k/40$ to the nearest integer. This keeps cycles per intake as close as the new grid allows. It does not assert exact frequency equality.

| Original bin | Predicted and observed bin | Opening pairs in the counting model | Earlier native pairs | New native pairs |
|---:|---:|---:|---:|---:|
| 7 | 9 | 828 | 16 | 8 |
| 11 | 14 | 270 | 4 | 2 |
| 14 | 18 | 273 | 0 | 4 |
| 18 | 23 | 816 | 12 | 2 |

The new panel includes unmodified openings at seeds 1485 and 1486 and two targeted openings. Both receipt priorities are counted. They duplicate the answers. Opposite service traversals give identical books and are counted once. These are checks of a finite prediction, not independent statistical samples.

**Control.** Apply the same rule to $D^2$ on both copies. In 136 of 2,187 opening pairs the leading bin changes from 11 to 9 instead of the predicted 14. The rule misses 2 of 32 earlier pairs and 6 of 16 new pairs, including both priorities at unmodified bounded Level 202 seed 1486.

[A decay test](transfer/README.md) fits the first four correlations exactly. Later readings rule out all positive mixtures of decay rates on that clock.

## How much must 8 remember?

In the [counting model](../read.py) use the supplied cyclic door orders and enumerate all $3^6$ common openings apart from the sponsor, which pays every door, and all three new worker openings. Allow every starting position in the original repeating cycle. **27 consecutive signed readings suffice to predict the new signed bin.** With only 26, identical histories can lead to 18 or 23. With the sign erased, 39 readings suffice for that same signed prediction and 38 can still tie. These are follow-up bounds for a lookup using the entire ordered prefix. They do not repair the squared peak rule.

For a period $p$, form the cyclic sums $C_j=\sum_s D_sD_{s+j}$. Power at bin $k$ is $\sum_j C_j\cos(2\pi k j/p)$. Compare bins 1 through $\lfloor p/2\rfloor$ without doubling. The check bounds each cosine error by $10^{-8}$ and verifies the winning margin exceeds twice the power error bound. It repeats the power calculation for the squared record.

**What the revival tests.** With uniformly sampled starting marks the signed mean is zero and $C_1<0$ in every case. This excludes a stationary same-observable covariance made of positive mixtures of nonnegative decaying modes on this mark clock. A single undamped cosine also fails, since $C_0 C_2\ne 2C_1^2-C_0^2$. Ordinary cyclic payment and return explain the repeated signal. This test establishes neither wave propagation nor a physical energy, elapsed seconds or persistence after funding runs out.

Run `python3 -IBS check.py` to enumerate the openings and verify the receipts and forecasts. Run `python3 -IB acquire.py` with the simulation dependencies to regenerate both traversals in memory and compare the stored books.
