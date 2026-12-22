# Home 1 receives an answer from the opposite patch in two writes

**One receiver can read the answer from its own last contact word.**
With both switches enabled the message passes five contacts and the
reply passes five others. Both trips fit between the first and third
closes at 1. The optical geometry inferred from the earlier electric
response needs **more than 2.7753 wall periods** for this exchange,
even with an unknown common detection delay. These two timings cannot
use the same cone under the assumptions below.

[Plan](ROUND_PLAN.md) · [Acquisition](round_runs.py) ·
[Receipts](round_receipts.json) · [Delivered records](round.npz) ·
[Reader](round_trip.py) · [Results](round_trip.json) ·
[Checks](test_round.py) · [Lean inequalities](Round.lean)

## 1 · Two laboratory switches and the unchanged law

Use one vacancy at 1, one double at 9 and single loads elsewhere on
a complete L0 sphere. Keep them in place for the first write. Use a
full first port turn as in the bearing calibration. Order the ballot
so that initially tied contacts inside each path occur in sequence.
Use a closing error of magnitude 12 in the input noise units on the
first edge of each path one write earlier. Set the other offer
comparisons to pass on a vacancy and hold the double. The law
calculates the actual priorities, current, fields, detector signs
and resulting loads.

* On write 2 interchange the offers on 1–0 to send. The vacancy
  reaches 12 through 0, 4, 7 and 17.
* On write 3 interchange the offers on 12–11 to enable the answer.
  A vacancy at 12 returns to 1 through 11, 10, 15 and 5.
* Release all controls after write 3. Run every arm through settlement
  using the pinned Collider kernel. Check the other legal service
  order and all twenty deliveries per arm. All 80 seals agree
  within their respective histories.

The two switches are independently set by the experimenter. The
second offer is used even without a request. Its ability to transmit
the answer depends on the load received at 12. This tests a controlled
causal response. Autonomous decision making by 12 and the occurrence
rate of this apparatus on random starts are separate questions.
Each switch exchanges both offers on one seam. Localizing this
operation to its intended endpoint patch, for example to the shared
seam, is an assumption. A bit made available earlier elsewhere
would not test this round trip.

## 2a · Read one word locally

Use the last local code at each specified write. Code 10 ends with
the observer vacant, code 40 with the observer single. At 12 read a
vacancy as a request. At 1 **after sending**, read a vacancy as a
positive answer. No remote journal, shared clock origin, seed, path,
closing time of the run or matched noise sample enters either read.

| Send | Enable reply | Home 12 on write 2 | Home 1 on write 3 | Settled at |
|---:|---:|---:|---:|---:|
| 0 | 0 | 40 | 10 | 4 |
| 0 | 1 | 40 | 10 | 4 |
| 1 | 0 | 10 | 40 | 17 |
| 1 | 1 | 10 | 10 | 10 |

The first two arms are the control. With no request, the same
closing code at 1 cannot identify the reply setting. The four
arms exhaust this switch table on one preparation. They are
not independent trials of a noisy receiver.

**Audit.** For either setting of the other switch, the two records
match over every earlier active word, visit, meter, sign and stop
flag. At the chosen write every appointment agrees. Only the two
offers on the specified edge exchange order at opening. At the
receiving home the incident opening readings and visit order
agree even on the receiving write. In the two send arms the
three local codes at 1 on write 3 are respectively $(40,40,40)$
and $(40,28,10)$. The difference in the second contact is a
recorded transfer. The full shared words give the ten signed gains
and the same unreset hand. The hand in the enabled arm reaches its
first detector at 9 on write 10. Its phase plays no part in decoding
the reply.

## Two different arrival readings on those very arms

The [follow-up reader](response.py) holds back the electric closes
and the next ring readings. It uses the observed signed gains
through the switch and the full first turn. For two runs identical
until that switch, the earlier electric contribution and loop kick
cancel. The predicted change of the electric close is exactly the
gain difference. The same shift should appear in the next opening
midpoint. The ring meter samples before the drift, so its change
should vanish at the switch. For the next sample compute the signed
circulation $v$ from the [gain recurrence](MEETING.md). Subtract the
two complex trace predictions $3e^{iv/3}$ and $2e^{-iv/2}$ between
the enabled and disabled arms.

The [measured differences](response.json) agree within $10^{-10}$
on all edges and rings. Both request and reply affect exactly five
electric closes. The receiving edge changes by −1 at 12 on write 2
and at 1 on write 3 in the respective comparisons. No ring changes
on the switching write. Six change one write later, including two
at the receiving home. Without a send, enabling the answer gives
zero on all these comparisons. The meter subtractions use matched
laboratory noise. The local word decoder above needs no such match.
This distinguishes a response to current on the receiving edge
from the spread of a pulse with subsequent transfers suppressed.

## 2b · Why changing the lapse cannot make the timings agree

Assume both laboratories use the same wall calibration with unit
local light speed. Home 1 counts $\pi/(6\ln3)$ per active write in
its modular reference. Use one such period as the proposed unit of
wall duration. The causal test needs the following links.

1. The request is generated no earlier than the first close at 1.
   The reply follows reception at 12 and can be read by the third
   close at 1. Those two local intervals together last two wall
   periods. No synchronization with 12 enters this hypothesis.
2. Localize the two ends in their closed patches. This allows
   different points on arrival and departure. Any time taken to
   connect them contributes a nonnegative delay.
3. Use the same increasing concave optical distance $D(\theta)$
   with $D(0)=0$ as in the [radar calibration](PATCH.md), with
   edge midpoint radar contacts and no faster route. The first
   visible radar bin must sample $D$ plus the stated latency.
   For contact messages $D$ need only bound travel time from below.
   This includes the angular distances
   of the round screen and of **every** spherical optical cap with
   any positive conformal factor preserving wall clocks.

The [measured chart](../exchange/chart.json) has corners $(0,5,1)$
and $(3,2,6)$ at the two homes. Every dot product across the patches
is at most $-1/\sqrt5$. Convex combinations keep this upper bound.
Normalizing only makes a negative dot product more negative. Thus
both legs span at least $\alpha=\arccos(-1/\sqrt5)=116.56505\ldots°$.

The earlier bidirectional response bins at $\beta=144°$ and
$\gamma=60°$ give $D(\beta)>2$ for prompt visibility. With a
common unknown latency they give $D(\beta)-D(\gamma)>1$.
This subtraction allows a fixed offset at each radar station.
Concavity implies

$$
 2D(\alpha)\ge \frac{2\alpha}{\beta}D(\beta)
 \ge \frac{2\alpha}{\beta-\gamma}[D(\beta)-D(\gamma)].
$$

Thus the round trip needs more than 3.2379 periods for prompt
visibility or more than 2.7753 for a common delay. The [numerical
bounds](round_trip.json) allow $10^{-12}$ entry error in the
angular chart. The [Lean calculation](Round.lean) gives the
weaker exact excess of more than $16/21$ periods using only 116°
and the regular radar angles. This test avoids the earlier
[assumption of a moving body](RELEASE.md). A causal message alone
already needs the time.

## A constraint on the next description

If the clock and patch assignments hold, a common causal cone needs
$D(\alpha)\le1$. By the same concavity, the radar latency at
144° must then exceed that at 60° by **more than 0.2793 periods**,
including any difference in launch advance or propagation excess
over the fastest route. The first visible
electric change could be delayed by cancellations or response
dynamics. A control on [detector choice](../radar/RETRACE.md)
already cautions against equating the first change with a light
front. Another possibility is that the scheduled comparisons
cannot be localized to those patches or performed within those
physical clock intervals.

This is a test of a finite operational interpretation. It establishes
neither superluminal propagation nor a physical spacetime. The next
test is to predict which launch angles allow the fastest reply
when only local controls are available and intermediate sites have
no conditioned offers. Retain the failed and silent attempts.
Any continuum approximation restricted to a slower class of probes
must state that restriction and explain which faster comparisons
its observers can perform.
