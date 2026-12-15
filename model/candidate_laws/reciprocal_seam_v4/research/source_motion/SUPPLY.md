# Which field changes pay for the transfer?

## Initial placement

C uses the [two-link source](../electric_source/WORK.md) with
(n,count) = (54,3) and both contacts parked. The probability of
emission is .37681534. The battery drops .5 per emission on this
setting. Both connectors together cost the same before and after.
The switch returns the mean battery drop by the source sign identity.
The charged home is filtered by the [72 comparisons](../native_pairs/MOTION.md)
on the first contact. The conditional flag probabilities and costs
are in the preparation records. The total yields are .19259939 and
.19108600. The selected stock is offered to the guide. C keeps the
conjugate, and repeats the preparation for a second offer when needed.
Equal-price storage, coherent transfer and the analyser are apparatus
assumptions. In particular this experiment supplies a change from
the source booking to the guide booking.

## Wire records for the guide

A contact has two input feeders and a terminal link from home to
tip. The first feeder is used when either seat is occupied, the second
when both are occupied. A single at the tip changes the same tail
reading as a double. The tip record fixes the tail cost d from the
[release rule](RELEASE.md). With no fixed exterior charge at this
one-link tip, the empty reading has to be zero. The test at f = −1
uses a different exterior preparation.

The [wiring replay](wiring.py) orders the used A and B feeders, appends
one B feeder per parked partner and matches by rank. Each input has
its own binary fan to the possible destinations. Each output has a
reversed fan. Their corresponding leaves connect. Every branch vertex
has at most three gateways. A given feeder uses at most one path.
Distinct simultaneous paths have no common edge. A write subtracts
three along the entire oriented path. The source sees −3, the
destination sees +3 and all internal changes cancel. Opposite
readings and the inverse are checked by the parent electric register.

The layout with two parking ports gives 80 paths. The replay enumerates
all 32318 supported four-receiver words. It checks every path and
disjointness for every simultaneous matching. The pairing is canonical.
Uncontrolled circulation histories on the cycles would require extra
records.

## Three ways to pay

| Connector | Initial squared field sum on the wires | Nonzero exterior sites on blank wires | Largest number of written links |
| --- | ---: | ---: | ---: |
| Two links with readings 1, 2 | 1910 | 622 | 152 |
| Four links and a return | 10314 | 0 | 304 |
| Zero readings and separate supply | 0 | 0 | 152 |

Each row counts only the wire network. The terminals, preparation and
supply use distinct accounts. Divide a change of the squared sum by
108 for phase units. In the first design the readings become −2, −1.
In the second, each section begins with (0,3,3,0) and a return of 3
from the third internal vertex to the first. The write leaves
(−3,0,0,−3) and the unchanged return. Both designs pay exactly on
held fields.

**A free field step changes the comparison.** On the single triangle
of the second section the initial total is 27 with either booking.
One parent electric curl step gives electric squared sums 12 and 76/3.
The inverse restores both inputs. This calculation concerns the
electric price only. The magnetic field also changes. No violation of
total energy conservation follows.

In the third design k written links cost 9k. A separate path initially
holds a lower, L vacancies and three distinct colours. Its successive
outward fields are −3 on L+1 links, then −2 and −1. The exterior is
zero everywhere. Moving the lower k places toward the colours by
ordinary whole exchanges gives squared sum 9(L−k)+14, so the two
accounts always total 9L+14. The replay checks every forward and
reverse position, every opposite reading and the divergence. At
L = 152 the register starts at 1382. Fourteen words need its last
position. One fewer step cannot fund those words on this layout.

## Which operation is supplied?

Encode each word with its canonical electric copies, parked partners
and battery position k. Distinct words remain orthogonal. Apply each
nonzero generator entry between the two corresponding encoded words
with its Hermitian reverse. The extra diagonal wire and supply price
is constant. This gives an isometric implementation on the encoded
span. It requires a coordinated update of every changed route and
the battery. The replay checks the finite records and their work,
without deriving a local compiler or accounting for intermediate
controller power. Free curl evolution during the booking is excluded.

Read phase-sensitive outputs by coherent recombination of the encoded
alternatives. A permanent copy of k before recombination projects the
word bank into sectors of common k. On the two-receiver [pulse](pulse.py)
the two pair-sign differences then vanish. The reader rejects the
work estimate. Even a supply that pays the correct amount can thus
destroy the measurement.
