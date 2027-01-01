# Two exit comparisons determine the weights of 144 records

**2a and 2b · [Native records](tour.json.gz) · [Replay](selection.py) · [How W identifies the opening](SEVEN.md)**

On the [primed five-reader paths](README.md), two tests of joint reports select the uniform distribution over the 144 last-door patterns **among distributions unchanged by one cleared grant at the nearer source**. One test leaves a free choice. The two together fix how often any subsequent experiment on these patterns gives each answer, provided the rest of its preparation is fixed. No entropy optimum is assumed.

The tests compare how often two observers report their exits together with their measured responses to funding each other. The same mean responses occur on shorter tours that fail the tests. [Two observers can check stationarity from 41 reports](#can-f-and-g-check-stationarity-themselves). This is a finite result on six placements and both inlet priorities, with the two openings at each placement kept separate.

## What the observers do

Use U–B–W–D with E at U or D. Call the endpoint touching E the near buyer, the opposite endpoint F, and F’s neighbour on the path G. At clearance every worker holds its resident unit. Each records its last numbered outgoing door. Take the report **before** the next grant. For each of F’s two collector doors $i$, let $X_i$ indicate that F last used it. Let $Y$ indicate that G last used its single collector door.

On one copy give F one extra unit and count the issues G makes before clearance. On another give G one and count F’s issues. Call the means $x,y$ in that order across the **same** starting records and weights as the two reports. Test both equations
$$
r_i=\operatorname{Cov}(X_i,Y)+xy/9=0,\qquad i=1,2.
$$
A complete turn issues three times. The factor nine converts the product of issue counts to the product of turn counts. The counts require no conversion between clock durations. A later choice of a different sampling distribution for either measurement changes the test.

## Why the two tests suffice

A legal last-door pattern has no pair that last paid each other. At clearance a payment to another worker requires the recipient to issue again. The active contacts form a path, so mutual last payments are the only possible cycles. Of $3^5$ patterns, $4\cdot3^3$ count a forbidden edge and $3\cdot3$ count two disjoint forbidden edges. Inclusion and exclusion leave 144. The [far buyer’s tour](../../../experiments/tidal_shape/reply_area/extension/README.md#the-source-that-fails-the-volume-test) visits all of them once.

The [reader](selection.py) reconstructs that tour and checks an independent native grant at the near buyer on a copy of **every** position. The resulting permutation comprises three cycles of length 48. A stationary distribution is uniform within each cycle. The weights of the three cycles can still differ.

On each cycle the measured sums are as follows. Each column uses all 48 starts, including those that produced no issues at the other reader.

| Reading | Sum per cycle |
|---|---:|
| G reports its exit | 21 |
| F reports a specified exit and G reports its exit | 7 |
| G issues after F’s grant | 21 |
| F issues after G’s grant | 21 |
| F reports a specified exit | 19 on one cycle, 18 on the other two |

The two F exits single out **different** cycles on every opening. If $p_i$ is the weight on the cycle giving 19 for exit $i$, the data give
$$
r_i=\frac7{48}-\frac{18+p_i}{48}\frac{21}{48}
               +\frac19\left(\frac{21}{48}\right)^2
   =\frac{7(1-3p_i)}{2304}.
$$
Each equality forces one weight to $1/3$. Normalization fixes the third. Conversely, the uniform table gives both equalities. One equality admits, for example, weights $1/3,2/3,0$ with the tested cycle first.

With the cycle counts exact, an uncertainty $|r_i|\le\epsilon_i$ gives $|p_i-1/3|\le768\epsilon_i/7$. The total variation distance from the uniform distribution is at most $768(\epsilon_1+\epsilon_2)/7$, by normalization. This bounds the change in probability of any fixed follow-up decision.

**Why stationarity matters.** On U,B,W,D,E at 3,0,5,12,27 the far tour starts with last doors $(1,2,1,1,1)$. After 34 grants it has $(1,2,1,1,2)$. F and G give identical reports and both measured count responses agree. Move the weight of the second position onto the first. E’s last door distribution changes and both equations still hold. The reader finds such a pair on every chart. This reweighting fails the near buyer’s stationarity test.

## Can F and G check stationarity themselves?

Yes. No observer has to see the five last doors together. At each clearance record just **F’s numbered last door and G’s one exit bit**. Include the starting report. Between reports fund the near buyer once and let the purchase clear. Compare the distribution of 41 successive reports with the distribution of the same window shifted forward one grant. This takes 42 reports on each starting copy. The test concerns distributions, not equality of adjacent reports on an individual trial.

On each of the 24 charts the 144 starts give 144 different words of length 41. The [window reader](windows.py) composes the measured one-grant transitions and checks this directly. The probability of each word is therefore the weight of just one start. Equality of the two window distributions is equivalent to stationarity. The two covariance equations then give uniformity. All these conditions can be checked on the registers of F and G and the one-unit trials. On a full tour the shift permutes the 144 positions, so this premise is discharged. A single short cycle also passes the shift test, yet fails the covariance tests.

**Forty can fail even with both covariance tests.** On 3,0,5,12,27, number the far tour from zero after priming. The pairs of positions $(6,61),(7,62),(8,63)$ have equal first 40 reports within each pair. At report 41 they differ. Write $T$ for the near step. Prescribe
$$
q(v)-q(T^{-1}v)=\delta(v)/1440,
$$
where $\delta$ is $+1$ at 6,7,8, $-1$ at 61,62,63 and zero elsewhere. The differences sum to zero on each near cycle. Integrate along each cycle and choose its additive constant to give the cycle weight $1/3$. The two 40-report distributions agree because the six signed differences cancel in pairs.

Finally correct the two covariance residuals. For exit $i$, add $r_i/\mathbb E[Y]$ to **each position** on its exceptional cycle. On the third cycle subtract the sum of the two increments per position. The response means, the joint frequencies and $\mathbb E[Y]$ stay fixed because their cycle sums agree. The F marginal for exit $i$ increases by precisely its increment, so both residuals vanish. These shifts preserve the prescribed differences. The exact [check](windows.py) finds positive weights $167/23040,97/13824,151/23040,437/69120$ with multiplicities $60,37,36,11$. They sum to one. The 41-report distributions disagree. This establishes sharpness for the stated two-report alphabet and tests across the registered charts.

## A prediction at fixed U and B

Keep U and B as the reporters even when E moves. Use their registered collector doors. Let $A,B'$ be the two exit indicators. Let $x$ now count B issues in response to U, and $y$ the reverse. The native one-unit trials give the following comparisons.

| E touches | Positions | Tours | Mean $x=y$ | $\operatorname{Cov}(A,B')$ | $-xy/9$ |
|---|---:|---:|---:|---:|---:|
| D | 144 | 12 | 7/16 | −49/2304 | −49/2304 |
| D | 48 | 12 | 7/16 | −7/384 | −49/2304 |
| U | 144 | 12 | 1/2 | −1/36 | −1/36 |
| U | 48 | 10 | 1/2 | −19/768 | −1/36 |
| U | 48 | 2 | 1/2 | −13/384 | −1/36 |

The 48-position controls start at the registered priming. One such orbit per opening is shown here. The proof above uses the near grant on all 144 positions to cover the other orbits too.

On the selected table U and B both report their marked exits 21 times out of 144 with E at D and 24 times with E at U. The joint frequencies are $7/48$ and $1/6$. They equal $64A_W^2$ from the [independent work survey](../../../experiments/tidal_shape/reply_area/extension/README.md#what-the-buyers-measured) at the same reader volume $S=17/144$. [One purchase at W](SEVEN.md) predicts which pair of readings to expect. This selects weights for an observer experiment. It leaves open why an unprepared history would supply the stationary sampling and the two equalities. Physical area, stress and a prediction of acceleration require further premises.

## Reproduce the comparison

Run `python3 -IBS selection.py`, `python3 -IBS windows.py` and `python3 -IBS seven.py`. The readers reconstruct the 144- and 48-position tours from the original receipts, then replay each purchase in [the new records](tour.json.gz). Run `python3 -IB tour.py` with NumPy and a C compiler for both native traversal orders. The 4,608 starts are 24 full and 24 short tours. Each has four one-unit purchases on separate copies and W’s probe on a fifth. Four more purchases test the lower price. The 23,044 records per order include overlapping preparations and repeated measurements. No independence of trials is used.
