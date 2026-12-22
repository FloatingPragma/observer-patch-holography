# Can one conversion of local counts time both trips?

**No fixed increasing conversion of ready and wait counts at homes
5 and 19 passes both flat return tests on a recorded pair of trips.**
Even allowing a different conversion at each home fails. In each
place the clock recorded more of both answers when the moving sign
was there than when it was away.

[Calculation](reunion.py) · [All immediate returns](reunion.json) ·
[Two archived releases](row_04/MOBILE.md) · [Low reserve](RETURN_TIME.md).
From the repository root run

~~~sh
python -m model.candidate_laws.duet.openwave.reunion
~~~

## 2b · Two trips on the same record

Read the freely moving double that started in the triplet T on the
20-home sphere at reserve 19. The [archive](row_04/mobile.json.gz)
stores local readiness masks and work and phase answers. Reconstruct
the movements from the opening and joint comparisons, as in the
[mobile reader](row_04/mobile.py). Independently, each movement
leaves one work and one phase answer at the new single. There are
no other such pairs in this release. The receipt checks the hash of
the decompressed record against the original.

Count from just after a transfer through the next transfer. Keep
a trip if this second movement brings the sign back to the same
home. Retain every wait, hold and payment in between. The receiving
home's clock at arrival still concerns its previous hand. Start
counting its responses on the next question. The two ends witness
both transfers. No common ordering of the intervening questions
is needed.

| Transfer of the double | Home 5 cumulative ready, wait | Home 19 cumulative ready, wait |
| --- | ---: | ---: |
| 58 from 5 to 19 | 752, 1294 | 600, 1386 |
| 59 from 19 to 5 | 775, 1338 | 624, 1438 |
| 60 from 5 to 19 | 802, 1387 | 645, 1480 |

The first trip gives home 5 the pair $(23,44)$ while the travelling
sign records $(24,52)$ at 19. The second gives home 19 the pair
$(21,42)$ while the sign records $(27,49)$ at 5. The middle event
ends the first interval and begins the second. It contributes one
ready answer to each list in the first interval only.

## 1 · What these readings rule out

Suppose an interval of $r$ ready and $w$ wait answers at home $i$
represents duration $f_i(r,w)$. The same conversion applies in
either role. Require only that increasing **both** counts increases
the duration. This includes positive multiples of ready ticks,
all questions or any nonzero nonnegative combination of the two.
Different scales at every home are allowed.

Suppose also that each departure and return is described using a
flat inertial frame at the home of departure and a timelike
traveller. With home duration $D$, carried duration $\tau$ and
displacement $R$ at a split in that frame, the [finite return
bound](https://github.com/FloatingPragma/observer-patch-holography/blob/f74689009/model/candidate_laws/unison_thread/seat_twin/Twin.lean#L22) gives
$\tau^2+4R^2\le D^2$ in units with limiting speed one. Only
$\tau\le D$ is needed. The two tests would force

$$
 f_5(23,44)\ \ge\ f_{19}(24,52)\
 >\ f_{19}(21,42)\ \ge\ f_5(27,49)\
 >\ f_5(23,44).
$$

This contradiction needs no physical assignment of distance to a
contact. It is conditional on both home frames and the proposed
clock and carrier identification. A handoff time, clock response
depending on price, a different moving clock or noninertial home
can change the comparison.

For fixed nonnegative rates per ready and per wait, the two
ratios of carried to home duration have product at least

$$
 \min(27/23,49/44)\ \min(24/21,52/42)=14/11.
$$

Even if each duration can move independently by a relative error
$\epsilon$, satisfying both inequalities requires
$(1-\epsilon)^2(14/11)\le(1+\epsilon)^2$. Thus a bound below
6.02 percent cannot suffice for this conversion. This is a
necessary error allowance. No physical error bar is inferred.

## 2a · Sensitivity and repetition

The search includes all 36 immediate returns among the 89 T moves
and all 22 among the 59 D moves in the [separate doublet
release](row_04/MOBILE.md). It compares every pair of returns on
the same edge with reversed roles. Three T pairs contradict all
nonnegative linear rates in the product test. No D pair gives
that particular certificate. With ready counts alone, ten D pairs
and twelve T pairs fail. These overlapping comparisons were found
retrospectively. They supply counterexamples to exact conversions,
without estimating a failure rate or excluding stochastic clocks.
The altered reset release is excluded.

There is a separate prediction on the low-reserve D launch in
[the return experiment](RETURN_TIME.md). There both ends have
fixed ready probability $d$ up to the refund. Restrict the lottery
to proposals touching either home. The refund probability is
$h=.052d^2$. The difference in counts at the two ends takes a
step in each direction with probability $a$ per direction. For
question counts $a=.34$. For ready counts
$a=.34d+.32d(1-d)$. The remaining probability holds the difference
fixed or ends the comparison with zero final increment.

Let $P_k$ be the probability that the count difference ends at
integer $k$. Conditioning on the first offer gives

$$
 (h+2a)P_k=h\,1_{k=0}+a(P_{k-1}+P_{k+1}).
$$

The normalized decaying solution has $P_0=\sqrt{h/(h+4a)}$ and
$P_k=P_0[(1-P_0)/(1+P_0)]^{|k|}$. A direct sum through 600
offers checks the central probabilities with remaining mass below
$10^{-12}$. For ready ticks $P_0=.187711$ and the carried count
exceeds the home count with probability .406144. With the same
conversion factor and a strictly positive separation required
on every trip, equality also fails, giving .593856.

Allowing each home a fixed rate at each price does not rescue
an **exact** claim on all low-reserve D trips. Before the refund
all prices stay at three. For any finite $m$, there is positive
probability of $m$ extra ready answers at 6 on empty reserve
offers with 15 before the immediate refund, with no intervening
question at 0. Both 6 and 15 can answer ready each time. The
home duration then covers one ready answer, the carried duration
$m+1$. Any two finite positive rates at that price eventually
fail. A model of noisy counts need not satisfy this exact test.

More generally, count **all questions**, including waits, on
a freely returning lone sign. Follow the current holder, switching
only after a handoff. Each L0 home has the same probability $11/80$
of participating in the next proposal. Before each proposal that
enters the comparison the holder is known from the past. The two
expected count increments are equal, even if the readiness and
movement probabilities differ. Sum the expected difference up to
the first reunion. The [finite funding and recurrence proof](row_04/MOBILE.md)
bounds the waiting tail by a geometric tail in blocks, so the sum
converges absolutely. The two question counts have equal means.
This argument uses proposal order only to calculate probabilities.

If these counts in a common unit were unbiased measurements of
proper elapsed times on that complete ensemble, a positive strict
lag on some trips and a nonnegative lag on all would contradict
the equal means. The result need not hold on a sample selected
by its later path, including the immediate returns above. Testing
[clock transfer and motion](../../../candidate_laws/REQUIREMENTS.md#clocks-and-signals)
still requires an independent time calibration on the chosen body.
