# One listener can recover all three remote responses

**Either home 12 or home 13 can tell which of the eight combinations
of fast and slow responses remains at homes 2, 3, 4.** The listener
needs only its own reserve, the names of its neighbours and its own
list of offers and payments. The price reports of other homes used
in the [two-question test](FAR_FACE.md) can be hidden. The separation
is very small.

[Reproduce](far_ports.py) · [Opening](MATCHED_ORDER.md) ·
[Order of the returning names](FAR_ORDER.md)

## 2a · A single half leaves the listener

Use the [two released units](FLOOR_PAIR.md) after the controlled
3–4 meeting. Keep all replies. The observer recognizes incoming
reserve 5 on its own questions. This accounts for all four spare
halves, so the full payment has already occurred and every other
home is at its floor.

Record each successful payment from this full reserve and the
neighbour $i$ who received it. Until the listener's next **outgoing
reserve offer**, one half is away unless it has already returned.
Stop at the first receipt or that outgoing offer, whichever comes
first. Count one for a receipt from $i$ and zero for every other
result, including an outgoing offer refused by either party.
This is a stopped observation of the ordinary lottery. No further
payment is blocked by the instrument.

Read one fraction for each of three names. At 12 they are 11, 13
and 17. At 13 they are 12, 14 and 18. The [calculation](far_ports.py)
gives the full intervals. Here are representative ranges at 12
as **excesses in millionths** above .156529229654275.

| Homes with slow response T | Via 11 | Via 13 | Via 17 |
|---|---:|---:|---:|
| None | 0 | 0 | 0 |
| 2 | .004 to .015 | 1.749 to 3.391 | 1.749 to 3.391 |
| 3 | .049 to .101 | 1.289 to 2.509 | 45.449 to 87.125 |
| 4 | 1.289 to 2.509 | .049 to .101 | 45.449 to 87.125 |
| 3 and 4 | 1.329 to 2.589 | 1.329 to 2.589 | 91.312 to 174.439 |
| 2, 3 and 4 | 1.334 to 2.604 | 3.088 to 5.984 | 92.667 to 177.127 |

The zero row defines the rounded baseline. The decision uses the
unrounded bounds. Any two boxes differ in at least one coordinate
by more than $4.9\,10^{-7}$. The two closest at 12 correspond to
3 and 4 slow versus all three slow. An address-blind control loses
information. Reflect the graph fixing 12 and 17, exchanging 11 with
13 and 3 with 4. All contact types at the one triplet in the two
single-T cases correspond. With matching initial triplet preparations,
erasing neighbour names leaves the same law for this reserve test.
A sign convention for naming the neighbours is a calibration.

## 1 · Why a variable response cannot bridge the gap

Until stopping, the listener has three halves, the away holder $x$
one. For an ordinary step out of $x$ the weight in 1200 slots is

$$
 w_{xy}=2\exp((g_x+g_y-6.5)/16).
$$

A return to the listener instead uses total price 8. Both hands
on that last edge are upper and the return weight is
$2\exp((2\gamma-8)/16)$. The listener's next outgoing offer stops
on six slots, independently of readiness. Touches with no transfer
can change the hidden responses.

Given the past, the three weights out of $x$ are a common mixture
of the corner vectors obtained by assigning each T score 0 or 1
and every D score $\gamma$. This follows by taking the diagonal
of the joint readiness effects in the common score basis before
the offer. No independence among T homes is required. Do not
optimize the three edges separately here.

For each starting port let $V(x)$ be a proposed bound on the
probability of returning through that port. On the step into the
listener use the boundary value one on that port and zero elsewhere.
Test every score corner at every holder using the residual

$$
R(x)=-6V(x)+\sum_{y\sim x}w_{xy}(V(y)-V(x)).
$$

A nonpositive residual gives an upper bound by conditioning on
the next proposal and stopping. A nonnegative residual gives a lower
bound. The error contribution from any uncompleted history vanishes
since each proposal offers an independent stopping chance of at least
$6/1200$. Hidden evolution can change the mixture at every step.

Policy iteration proposes a 19-entry vector. The certificate rounds
it to units of $10^{-15}$, encloses all weights by interval arithmetic
and verifies the one-sided inequality within $6\,10^{-12}$ using
integers. Shifting all interior entries outward by $10^{-12}$ absorbs
that residual. The result holds even at the first qualifying launch.

## 2b · Repeating the decision on one record

Each port sees infinitely many such launches almost surely, by
[the four-half recurrence](SETTLED_WORDS.md). The proof there for
11 applies at 12 and 13 because their neighbours are also upper.
Trials end before the next qualifying launch. Keep $10^{14}$
launches **per name**. For each name the conditional means remain
within the given interval, regardless of earlier outcomes. Bounded
martingale differences and a union over the six tails give

$$
6\exp[-2\,10^{14}(2.4\,10^{-7})^2]<.000060 .
$$

With that error allowance there is at most one compatible box.
Declare failure if there is none. This is a sufficient finite count,
with no practical duration claimed. Neither 12 nor 13 made a qualifying
launch in the short [archive](ORDER_CLOCK.md).

On the positive undo preparation, the T label at 3 alone distinguishes
the two orders with the [same 13-copy rule](ORDER_CLOCK.md). The
other two labels are allowed to vary. The information reaches the
listener through ordinary paid comparisons. Comparing names establishes
an orientation on the contact map. No physical angle or signal speed
is inferred.

~~~sh
python -B -m model.candidate_laws.duet.openwave.radar.far_ports
~~~
