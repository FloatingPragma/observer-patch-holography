# Two fixed landmarks in successive reports

**Home 5 can distinguish 19 from 17 using only which payments occur.**
In 8,192 consecutive returns, the chain passed through 19 about 52%
of the time. It passed through 17 about 29% of the time. Both can
occur in one report. Two ways of accounting for interruptions predict
the same corrected readings on every return, conditional on any past.

[Calculation](landmarks.py) · [Counts and first replay](landmarks.json)
· [Electric work from these reports](PROFILE.md)

## 2a · What the homes record

Start with [AA and the extra half at 5](PREPARE.md). Omit the supplied
5→19 payment of the [timing experiment](ECHO.md). From this point keep
the ordinary free lottery. Use this rule to read the delivered lists.

1. Home 5 records its next outgoing payment. The recipient records
   its own next outgoing payment after receipt, even if it receives
   other payments first. Continue through the first payment back to 5.
2. Mark whether 19 was visited on that chain, and independently
   whether 17 was visited. Begin a fresh report at 5 on the return,
   with no reset of the prices or the clocks.
3. At each sender also record the reserve questions in which it was
   to pay and answered ready, including any wait by the recipient.
   Each such question uses a ready tick of the sender. The payment
   at the end joins two local histories at one shared comparison.

The rule follows a sequence of matched events. After two halves meet,
one cannot identify which leaves next. No elapsed time between
disjoint events enters the calculation. In the two blocks the chain
made 81,012 and 82,296 payments, of which 7,134 and 7,234 respectively
went to homes that already had at least one spare half.

| Reports | Landmark | Visits | Using prices | Counting waits | Predicted ratio |
|---|---|---:|---:|---:|---:|
| 1–4,096 | 19 | 2,148 | .5244 ± .0078 | .5211 ± .0077 | 10/19 |
| 4,097–8,192 | 19 | 2,134 | .5208 ± .0078 | .5240 ± .0077 | 10/19 |
| 1–4,096 | 17 | 1,183 | .2885 ± .0071 | .2879 ± .0070 | 2/7 |
| 4,097–8,192 | 17 | 1,198 | .2923 ± .0071 | .2934 ± .0070 | 2/7 |

Visits count reports with at least one hit. The two ratios use the
same observations. The errors are estimated using the squared residuals
below. Switching the flag from 19 in the first block to 17 in the
second lowers the raw proportion by .23193. Relabelling the clocks
cannot cause that change.

## 1 · Bounds without either correction

At all times the current sender has a spare half. The spare counts
$h_j$ at its three neighbours sum to at most two. Given a payment
by the sender on a particular offer, the three destination weights
are proportional to $p_j=d z^{h_j}$ with the [upper-hand rates](ECHO.md).
Waiting until the next payment gives a mixture of these distributions.
Every chosen outgoing edge has probability at least $d^2 z^3/600$
per proposal while the chain waits at that home. A path of bounded
length leads to return. The stopping time therefore has a geometric
tail in blocks, uniformly in the previous reports.

For a target $t$, put value 1 at $t$ and 0 upon return to 5. Start
the interior lower and upper values at 0 and 1. At each update take
the least and greatest weighted neighbour means over the ten allowed
triples. Use a separate first step out of 5. Each update still bounds
the actual chance, including after any admissible history. Rounding
weights and means outwards with integers for 800 iterations gives

| Landmark | Lower probability | Upper probability |
|---|---:|---:|
| 19 | .494464156 | .555060138 |
| 17 | .256799120 | .319591789 |

These are bounds on conditional probabilities. Sample proportions can
fluctuate outside them. Even the most adverse allowed placements leave
a gap above .174 on the raw probabilities.

## 2a · Two exact relations

Set $v(5)=0$, $v(t)=1$ and solve $3v(i)=\sum_{j\sim i}v(j)$ at
the other homes. Write $c$ for the mean of $v$ on the three neighbours
of 5. The [rational values](landmarks.json) give the forecasts in the
table. For each target stop reading on its first visit or first return
to 5, whichever comes first. Let $H$ be its hit bit and write
$\Delta v=v(j)-v(i)$ for an offer from $i$ to $j$.

* **Using prices.** On payments use $w=z^{-h_j}$ from the incoming
  price. Record $X=H+\sum_{\rm paid}(w-1)\Delta v$ and $Y=w$ on
  the first payment. Multiplication by $w$ cancels the destination
  factor in the three weights.
* **Counting waits.** Use the donor-ready questions of step 3 above.
  Record $X=H+\sum_{\rm recipient\ waits}\Delta v$ and let $Y$ count
  these questions at 5, **including the successful departure**.
  Before the recipient answers, the three destinations are equally
  likely. The sender's readiness is the same for all three choices.
  This reading needs no price, rate constant or measured duration.

In each case $H$ is the sum of the paid increments. The weighted
increments have zero conditional mean in the interior. At 5 subtract
$c$ times the corresponding exposure. Summing to the stop gives
$\mathbb E[X-cY\mid\text{past}]=0$ for each report. Report $\sum X/\sum Y$
and the empirical error scale $\sqrt{\sum(X-cY)^2}/\sum Y$.
The identity applies to expectations. It does not assert independent
reports or an unbiased finite ratio. The [profile calculation](PROFILE.md)
also dispenses with the interior values as inputs to the detector.

## 2b · Limits of the comparison

The prediction applies at fixed contacts to a late observer reading
successive reports from one preparation. Moving the written energy
alone leaves the payment process unchanged. The flags could be
identical even if every physical length grew by a common factor.
For [OW-28](../GRAVITY.md) a separate proper scale, repeated optical
signals, redshift and an unfitted acceleration prediction are open.
The landmark swap tests sensitivity to a change of recipient.

The seeded calculation retains every donor-ready reserve offer from
a funded home. All skipped offers preserve prices and future rates
in this settled upper sector. Sampling a uniform funded donor and
neighbour and rejecting donor waits gives exactly that projection.
The first projected report is also replayed through both native
writer preparations. Entries give sender, recipient, prior spare
halves at the recipient and whether the payment succeeded. The replay
checks compatibility and gives no additional samples.

Run from the repository root with the Duet dependencies installed.

~~~sh
python -B -m model.candidate_laws.duet.openwave.energy_clock.landmarks
~~~
