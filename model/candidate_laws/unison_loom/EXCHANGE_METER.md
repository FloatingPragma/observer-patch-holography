# What distances can the recorded signs resolve?

**At least 13 distinct pairs come closer than 0.8 light
period under the tested travelling clock interpretation**
in a retrospective 95% comparison across four settlements.
Allow any split of the available time and any shorter proper
times. The choice of calibration matters. The records do
not identify which pairs, a positive separation or a rate
of growth.

[Plan](EXCHANGE_PLAN.md) · [Detector calculation](exchange_meter.py)
· [All panels](exchange_meter.json) · [Counts](exchange_count.json)
· [Independent checks](test_exchange.py) · [Exact-law test](EXCHANGE.md)

## 1 · Pair the two hands before reading the signs

In the same four [settlements](EXCHANGE_RANGE.md) and
the [52-write analysis](TRAVEL.md), take all pairs of
distinct homes where the hand from each is analysed at
the other on the same active label. Verify both routes
from their measured load tuples. No sign is reused in
the pooled test. There are 349, 400, 427 and 375 exchanges.
Count a pair separately on different spheres. Among 972
pairs, 381 recur. There are 548 exchanges in which both
hands are just one write old.

## 2a · A range comparison on the observed outcomes

Use the [comoving stations and clocks](EXCHANGE.md).
Keep a common proper period T and unknown starting offsets.
In this test each hand remains at the origin until the
start of its last write. Its proper time in that last
segment is u in periods. For age a its plus probability
is
\[
 p(u)=A+\Re(C\exp[-i\theta(a-1+u)]) .
\]
Assume the same instrument, independent conditional sign
errors and itineraries fixed before observing the signs.
Test the L1 rate and the declared rate separately. The
unknown rates of other clocks are outside this comparison.

In a flat or expanding chart let r be a lower bound on
the physical separation at the earlier of the two starts
of these final segments, divided by \(cT\). The two
available durations are x and \(2-x\). The offsets have
cancelled in their sum. The [proper time inequality](EXCHANGE.md)
requires
\[
 r\le x\le 2-r,\quad
 0\le u\le\sqrt{x^2-r^2},\quad
 0\le v\le\sqrt{(2-x)^2-r^2}.
\]
These necessary conditions allow both waits and variable
velocities. They even allow a different x at every test.
Giving the alternative that freedom weakens an exclusion.

### How each pair contributes to the score

On each arm put \(Q=p(1)\). Over
\(0\le u\le\sqrt{1-r^2}\) take the probability P
nearest Q and clip to \([10^{-5},1-10^{-5}]\).
This symmetric split only chooses the scoring rule.
Score plus with \(Q/P\) and minus with \((1-Q)/(1-P)\).
At true probability p the mean score is the linear
interpolation between the two scores.

For the pair divide the product by an upper bound M
on its expectation throughout the allowed region. Use
512 cells in x and give each arm its largest possible
duration within the cell. The endpoints and extrema
of the cosine then bound the means. Multiply and take
the maximum over cells. At r equal to one use the single
point. Allow \(10^{-8}\) in each probability, above
the [coefficient enclosures](exchange_calibration.json).
The extrema and statistics use floating point with the
margins in the reader. Use a factor of one when the
expected log score at the ordinary reference is no
better than zero. No measured sign chooses the factor.

The product over pairs has expectation at most one
under the tested lower bound. Its log S uses natural
units. Use the threshold \(\log(14/0.05)=5.635\)
rounded up for twelve fixed tests and two tangent
comparisons. The allowance is within this retrospective
family only. The declared and L1 rates are two separate
calibrations. Tests on subsets reuse signs.

| Lower range in light periods | S at L1 rate | S at declared rate | Exchanges below, L1 | Distinct pairs below, L1 |
| ---: | ---: | ---: | ---: | ---: |
| 0.5 | 0.65 | 0.57 | 0 | 0 |
| 0.7 | 1.99 | 2.28 | 0 | 0 |
| 0.8 | 9.52 | 9.76 | 16 | 13 |
| 0.9 | 25.89 | 26.81 | 46 | 33 |
| 0.95 | 43.83 | 44.88 | 61 | 42 |
| 1 | 108.58 | 109.75 | 67 | 48 |

### How to count exceptions

For an exchange below the proposed range replace M
by \(\max(M,M_0)\), with \(M_0\) calculated over the
entire range at zero. The resulting product still has
expectation at most one when applied to the true
assignment of near and far exchanges. Therefore, except
on the allowed tail, the near exchanges must cover the
excess of S over threshold by their log penalties
\(\max(0,\log M_0-\log M)\). Take the fewest possible
by sorting penalties largest first. For distinct pairs
sum the penalties within each pair before sorting.
[The calculation](exchange_count.py) subtracts a further
\(10^{-6}\) from the required excess. There is no
independent claim for each of the addresses.

At 0.8 the age-one subset gives 5.74, the first writes
alone 2.26, omitting L2-6093 gives 6.25, and the 14
exchanges involving 0 alone give −0.79. Reversing every
sign gives −151.65 on the full panel. At 0.9, using
only first and then only last visits to the 381 recurrent
pairs gives 13.57 and 8.05. No tested score forces two
visits below its threshold on the same pair. To check
this, allow one near visit per pair, paying its largest
penalty. These penalties already cover the excess in
all twelve tests. This is a limit on the inference.

## 2b · A weaker check of the mean

For a sign X in zero-one coding let \(s=p'(1)\).
Where \(p(u)/s\) is concave throughout \([0,2]\), the
expectation of \((X-Q)/s\) is at most \(u-1\). Use only
pairs with both arms eligible and slopes above 0.001 in
magnitude. For the two actual durations,
[the sum bound](Exchange.lean) gives
\(u+v\le2\sqrt{1-r^2}\). Negate the sum of the two
sign statistics. Its mean is at least
\(2(1-\sqrt{1-r^2})\). Use weights
\(w=1/(s_1^{-2}+s_2^{-2})\), normalize by their sum
and apply the one-sided Hoeffding margin
\(\sqrt{\log(14/0.05)/(2\sum w)}\) plus numerical
allowance. Convexity in squared range gives a limit on
the weighted root mean square. For L1 there are 161
eligible pairs and the margin is 3.39, larger than
the whole physical interval of the transformed mean.
This check is inconclusive.

The sharper count comparison also needs its hypotheses.
Reading a phase locally and sending the answer later,
changing the frequency in transit or changing the clock
calibration can evade it. None of these scores verifies
the identification of homes with physical stations.
