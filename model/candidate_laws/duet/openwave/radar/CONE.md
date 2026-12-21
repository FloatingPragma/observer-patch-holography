# Which way did the half leave the opposite home?

**The sender's clock alone gives no information about that direction.
The name on the returning payment does, even at the earliest possible
receipt.** The difference is tiny. The existing 512 returns resolve
a nearer control and leave the opposite-home comparison unresolved.

[Full-clock records](ENDPOINT.md) · [Calculation](cone.py) ·
[Rates and counts](cone.json) · [Positive contrast at every deadline](PORT.md)

## 2a · What can the sender actually read?

Use the [single spare half](../../SPEC.md) with singles everywhere,
blank edges and upper hands. At 0 mark the departure of the half.
Set a deadline of $d$ further ready ticks on 0's clock. Score one
if the first return to 0 is via 1 by that deadline. Every other case,
including no return by then, scores zero. The returning payment itself
adds one tick. Repeat the calculation counting all local questions.
No list from another home is needed to score either event.

The other record is the first destination chosen on leaving 13
after the launch. Its possible values are 12, 14 and 18. With one
spare there is a unique chain of matched payments. On a visit to
13 the three departures are equally likely and independent of the
record up to arrival. The direction of the successful offer is
also independent of the number of preceding marks at 0. All later
steps use ordinary offers. The model gives a random direction.
Choosing a message at will would require an additional control.

**Keep the misses.** A trip can return before reaching 13. The
next departure from 13 on continued operation is then uniform
independently of the completed score. Equivalently marginalize that
unseen direction with weight one third on each such trip. The
archive records these cases as misses. Only departures from 13
before return can affect the score. The probability difference
between destinations 14 and 12 is the joint contribution through
13 conditional on the direction, with the avoid contribution
cancelling. It includes the probability of reaching 13 in time.

| Deadline on 0 since departure | Via 1, difference on ready ticks | Via 1, difference on questions |
|---|---:|---:|
| 1 | $1.62856\,10^{-17}$ | $1.32092\,10^{-17}$ |
| 32 | $2.02324\,10^{-9}$ | $1.67079\,10^{-9}$ |
| 128 | .00002533 | .00002195 |
| 512 | .00585219 | .00559533 |
| Unlimited | $1/70$ | $1/70$ |

At any deadline the difference is **zero** if 0 ignores which
neighbour paid it. A rotation about 0 and 13 permutes the three
departures and the three return neighbours together. It preserves
the marks and arrival rules. The reader has no access to the
intermediate path in this comparison.

## A sensitivity control in the archived streams

In each of four launches use the [least numbered home two steps
away](ENDPOINT.md). Read its first outgoing direction relative to
the sender. Score a return via the unique neighbour between it and
the sender. At 0 that target is 2 and the return neighbour is 1.

| Direction from the two-step home | Visits | Came back via that neighbour | Expected given direction | By tick 32 |
|---|---:|---:|---:|---:|
| Inward | 76 | 46 | .63333 | 1 |
| Same contact distance | 58 | 18 | .31667 | 0 |
| Outward | 62 | 28 | .40000 | 0 |

The other 316 trips never reached the target. A return involving
that target by tick 32 through the specified port was expected on
.749 of **512** trials. One was seen. The predicted inward minus
outward contrast per launch in the local score at tick 32 is .004294.
With no deadline it is $7/81$. The complete calculation includes
returns avoiding the target. Their probability via the specified
port is $1/6$ in all three groups at unlimited time.

The inward fraction 46/76 exceeds 46/120 for the other two combined.
The one-sided fixed-margin probability for at least this separation
is .00191 under independence of direction and return port on visits.
This is a retrospective control on old runs. The endpoint rule and
cut at 32 were set before reading this split. The numbers do not
test an independent replication.

At five contacts, 157 trips visited the opposite home. In 55 of
those the outgoing destination there and the paying neighbour here
were themselves opposite. The model gives probability .30 against
one third for unrelated directions. The count is on the other side
of the null mean. The one-sided null probability of at most 55 is
.706. Fewer than $2\,10^{-14}$ trips in 512 are expected to reach
the opposite home and return by the next tick. The early prediction
comes from the finite calculation only.

## 2b · What this tests about a cone

Matching payments orders the outgoing, remote and return events.
In the tested dictionary a rule excluding any dependence of 0's
next-tick port on the fresh departure at 13 gives the wrong
probability. The same holds if **every** question is counted.
This tests a proposed exact delay in units of 0's records.
The lottery can give 0 no intervening question at all.

There is no inferred superluminal speed. A tick with a fluctuating
proper duration, a different physical signal, or a geometry in
which these graph separations are not physical ranges can still fit.
The first open comparison for OW-21, OW-27 and OW-29 is an
independent calibration relating this specific relay, the sender's
time resolution and a light return at the same separation. See
[the clock and geometry hypotheses](README.md). A directional
record by itself establishes neither a transverse wave nor
a gravitational delay. No grade changes.

~~~sh
python -B -m model.candidate_laws.duet.openwave.radar.cone
~~~
