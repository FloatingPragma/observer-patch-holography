# One observer reads the relative timing of two streams

**2a and 2b · Level-indexed repair v0.1 · Two bounded Level 202 placements.** An observer W sees exactly the same ordinary payments under four commands on the same opening. W can nevertheless tell when the relative timing of two other observers changes. W uses the clock marks already carried on those payments. With one calibration, four successive comparisons give **three clicks or one**. A second pulse restores the original answer.

The two individual streams have the same distributions in each measurement window. Retaining earlier counts lets either payee distinguish the timings. [Why this matters for a quantum interpretation](COUNTS.md)

## What W measures

U and V receive payments from F. Count one group between successive sets of three issues at each payee. In the observation windows, each misses one F payment in four groups. Call the separation $s$ the number of groups from U's omission to V's next omission. It is one or two.

| F | U | V | W | Initial separation with even $q$ |
|---:|---:|---:|---:|---:|
| 663005 | 662994 | 663006 | 663001 | 2 |
| 1727667 | 1727676 | 1728332 | 1728335 | 1 |

Register U and W. On W's $n$th receipt **from V**, let $R_n$ be the latest receipt count from U delivered to W. Read $X_t=R_{t+2}-R_{t+1}$. W needs only its own incoming doors and marks. The [reference service](../../../../../../../../../../../../../../service.c) propagates each known count by taking the maximum. No clock has been synchronized with another. The $t$ index labels a comparison in W's book.

Here is an example at $t=45$. The counts in each cell use four separate openings, $q=0,2,4,6$, once each. All use the same calibration at that placement.

| W | Neither pulse yet | First pulse given | Mean in both | Count a click on |
|---:|---|---|---:|---|
| 663001 | 0, 1, 2, 5 | 0, 2, 2, 4 | 2 | 2, 3 or 4 |
| 1728335 | 0, 3, 3, 4 | 0, 2, 3, 5 | 2.5 | 3 or 4 |

## One release at a time

Use [the same mounting](../../README.md). Begin P, H and D at 321 units each and the four branch stations at one. F receives $q$ additional units initially, from 0 through 7, and has two more reserved. In command 10, admit one after F completes group 32. In 01 do so after 64. In 11 do both. In 00 defer both. Admit all deferred units after group 104 and settle. F counts its own groups with one receipt from P. The apparatus supplies the schedule. The detector gets no command label.

For each $t$ use just the four even openings of command 00 to calibrate. Let $S$ be their sum of $X_t$. Divide $S-3$ by three, obtaining quotient $a$ and remainder $b$. Score one click when

$$a < X_t < a+b+2.$$

Keep this table of thresholds by placement and receipt number for all remaining openings and commands. For **every four consecutive comparisons within each window**, the click counts on a single release at 663001 with even $q$ are

| Command | $t=13…28$ | $45…60$ | $77…92$ |
|---|---:|---:|---:|
| 00 | 1 | 1 | 1 |
| 10 | 1 | 3 | 3 |
| 01 | 1 | 1 | 3 |
| 11 | 1 | 3 | 1 |

Odd $q$ interchanges 1 and 3. The second placement interchanges them again. Overlapping groups are dependent. The observations are exact finite counts.

The [forecast](PLAN.md) concerned the distributions and variances. The click rule follows from those distributions. The [replay](read.py) checks 768 four-opening distributions, including 96 used for their means and 672 reserved in full. Every prediction agrees. It also checks all 2,496 overlapping four-comparison intervals in the 64 two-pulse runs. All command choices on an opening leave W's entire ordinary payment word identical. In each window and parity group the ordered receipt strips of U and V **separately** have the same frequencies across commands, even with W's delivered marks on U's strip. The common issue triples are understood. This comparison omits the counts at entry to the window.

## Why a mean predicts a change in variance

Write $u_t,v_t$ for payment bits, $C_t$ for U's cumulative receipts through group $t$, and $h_t=C_t-C_{t-1}-u_t$ for U's other receipts. There are two other doors. The only three-contact route from U to W is U → F → V → W. When F pays V in group $t+1$, W's next receipt from V carries $C_t$. When that payment is missing, the preceding one delivered $C_{t-1}$ and no other route improves it. The replay checks the route, all matched contacts and the resulting latest marks. In particular

$$
X_t=v_{t+1}\big[h_t+u_t+(1-v_t)(h_{t-1}+u_{t-1})\big].
$$

At fixed $t$, $a=h_t$ and $b=h_{t-1}$ are common to the tested commands and openings at each placement. The four rotations have all four possible positions of U's omission, once each. Substitute $v_n=u_{n-s}$.

| Separation | Four advances | Clicks |
|---|---|---:|
| 1 | $0,a+1,a+1,a+b+1$ | 3 |
| 2 | $0,a,a+1,a+b+2$ | 1 |

Both sums equal $3a+b+3$. At separation two the sum of squares increases by $2(b+1)$, giving a population variance increase of $(b+1)/2$. The two frequencies also hold within **one** book even as $a,b$ change. At separation one the only miss is $v_{t+1}=0$. At separation two the only click has $v_t=v_{t+1}=u_t=1$. These events each occur once per four. No assignment of independent quantum probabilities enters.

**Timing control.** An initial check extended the regular pattern too far. On the second placement $v_{12}=u_{10}$ fails on four releases at separation two. At both placements the checks $u_{29}=u_{33}$ and $u_{61}=u_{65}$ each fail on four releases, across a possible grant. The formula requires the actual delivery of the preceding mark, and the separation at $v_t,v_{t+1}$. The replay retains all three boundary checks and all originally specified dates.

## Why these readers

In [the three single-grant commands](../WITNESS.md#can-one-recipient-read-both-payments), consider each directed choice of an active listener outside F,U,V and an active opposite-lane clock. Use only the listener's ordinary word and all its received foreign marks. The [path calculation](survey.py) distinguishes all three commands for **3 of 13,529** choices on the first placement and **6 of 13,359** on the second. Each counter is propagated independently on the same ordered contacts, so evaluating all columns together computes each separate passive registration. Only the corresponding column is available to a listener. For U and V themselves, no eligible single clock suffices. The one distinguishing column in their respective ambiguous pair belongs to the other payee, on the same lane.

We chose one successful listener per placement and ran the actual registration. With U as the clock, W sees advances 2, 1, 0 on its 68th receipt from V at 663001 and 3, 2, 0 on its 70th from V at 1728335. These six checks reproduce the path calculation used to choose the readers.

Run `python3 -IBS read.py` and `python3 -IBS test_outside.py` here for the [records](books.json.gz), the [earlier payment controls](COUNTS.md) and the [finite test](test_outside.py). Run `python3 -IB survey.py` with NumPy for the alternate registrations. To regenerate the records run `python3 -IB acquire.py` with NumPy and a C compiler. The [driver](acquire.py) compares both traversal orders on every two-pulse release.
