# Two currents turn together on a free release

**2a and 2b · OW-03 and OW-30 · Level-indexed repair v0.1.** On five of the 96 passive openings, a pair of signed currents takes a quarter turn at every one of eleven successive comparisons. On those five releases each current alone has the same distribution forward and backward. Together they record a direction. This survives a separate test on new books from [two-payment launches](TURN_PAIR.md), with one initial transient.

[Reader](joint_current.py) · [Passive records](passive.json.gz) · [Nine additional books per launch](joint_current.json.gz) · [Local measurements at U](FIRST_JOB.md)

## What the observers compare

On each bounded Level 202 patch U is 65180. Interleave U's receipts from P and S, 65157 and 65171. At the **end of each intake** use the [seven oriented loops](PASSIVE_CURRENT.md) to count payments newly in the signed past since the preceding marked intake closure. Compare 24 books, using the matching issue on each directed link by ordinal and checking the carried marks. Just as in the earlier test, stop tracing at the enrolled boundary. The first difference here ends at $P_5$ and starts at $S_4$. The last ends at $S_{10}$. Neither a global date nor simultaneity is needed.

Take $A$ and $B$ to be the first and fifth neighbouring loop currents in the [fixed list](passive_current.py), counting the centre as zero. U's own comparison bit is one if C (65183) paid in the same intake. Call a four-bit word slow when the third bit differs from the first. On the passive trials the following are the observed sequences, repeated three times.

| U from $P_5$ | Openings per patch and priority | $(A,B)$ |
|---|---:|---|
| 0011 | 3 | $(-1,0),(0,-1),(1,0),(0,1)$ |
| 1100 | 2 | $(1,0),(0,1),(-1,0),(0,-1)$ |
| 1010 or 0101 | 91 | The entire seven-current vector alternates with its negative. |

The sum of the seven squares alternates 2, 1 on the slow openings. On the others it stays at 2 or 3. The earlier [P-only comparison](PASSIVE_CURRENT.md) missed the rotation. Its intervals combine two successive vectors.

## A prediction tested on new books

Compute $D_n=A_n B_{n+1}-B_n A_{n+1}$. From the first pair predict whether U's four bits beginning at $P_9$ will be slow. A one predicts slow and a zero predicts fast. The first patch at ordinary priority gave the rule. Always predicting fast would already answer 91 of 96. The other three Level 202 panels gave five correct slow and 91 correct fast answers each. They repeat the same openings. This comparison uses completed books. The early currents need a retrospective comparison among the observers, with no new delivery to U.

Before acquiring the missing books for the twelve launch plans, we predicted **all eleven** values would be one for plans 1, 2, 3, 4, 13 and 24, and zero otherwise. These are the six plans with exactly one successful pulse, including two failed second attempts. The plan numbers use units of three receipts at X. The prediction was recorded in the working session, without public preregistration. All 48 bounded Level 202 runs agreed. Each run reproduced every old book and ticket. The nine additional books per run complete the current measurement. The stronger claim of a pure quarter turn from the very start fails on plan 4. The pair starts $(1,1),(0,1)$ with $D_0=1$, then follows the rotation from the second sample.

There are limits on both duration and transfer. On each complete Level 5 panel the first comparison still works against the initial four marks. Only three of 96 passive trials and none of twelve pulse plans sustain the predicted determinant through all eleven comparisons. On either patch, asking for another four marks from $P_{11}$ breaks the passive bit repeat on 16 openings and the full current repeat on 77. All 16 are among those 77. Loss of current repetition by itself is a poor predictor of that late bit change.

## A test of diffusion

On each slow **passive** history, weight the first four origins equally. These are empirical counts within a release. Each component has the same eight-sample word histogram after shifting the origins by one and under reversal. In either component $X$ the mean products at lags zero through three are $1/2,0,-1/2,0$, repeated through lag seven. The joint word histogram is stationary under that shift, but reversal changes it. Reversing and negating B restores it. Reversing and negating **both** currents preserves the discrepancy.

A stationary self-adjoint transfer for the same instantaneous scalar would require $C(2)=\|T X\|^2\ge 0$, even allowing negative eigenvalues. Allow **different diffusion steps** from P to S and S to P. For two positive self-adjoint contractions $T_1,T_2$ in the same real inner product take a unit vector $x$ and $s=\langle x,(T_1+T_2)x\rangle$. Since $T_i^2\le T_i$,

$$
2\langle x,T_1T_2 x\rangle =
\|(T_1+T_2)x\|^2-\|T_1 x\|^2-\|T_2 x\|^2
\ge s^2-s \ge -1/4.
$$

The bound is the same with the steps reversed. For the same scalar with $C(0)=1/2$, even a mixture over the two starting steps requires $C(2)\ge-1/16$. The measured $-1/2$ misses by at least $7/16$.

In addition, $\langle A_n B_{n+1}\rangle=1/2$ and $\langle B_n A_{n+1}\rangle=-1/2$. Any symmetric fit misses at least one by at least $1/2$.

These exclusions concern exact transfer fits to these correlations. The channels are interval currents on a particular choice of signed past. A model with distinct time reversal parities, a changing reader, or a directed classical cycle can evade the comparison. Exchanging the channels reverses the sign of $D$. No inference of quantum phase, a travelling wave or rest energy follows. A quarter turn per mark needs an additional interval calibration before it gives a frequency in seconds.

Run `python3 -IBS joint_current.py` here. Use `python3 -IB joint_current.py --repeat` in the native environment to reacquire the launch panel, compare all old records and match the nine extra books byte for byte.
