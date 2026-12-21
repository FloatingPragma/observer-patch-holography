# A stationary single detects the earlier circuit

**Home 2 can detect the orientation of an earlier circuit from
the chance of receiving a payment.** The difference is small.
Its source is a comparison in which the signed neighbour stays
put. The single at 9 changes its readiness before any price
or load changes on that comparison.

[Calculation](quiet_probe.py) · [Probabilities](quiet_probe.json) ·
[Direction and motion](RING_GATE.md). From the repository root run

~~~sh
python -m model.candidate_laws.duet.openwave.quiet_probe
~~~

## 2a · The offer at home 2

Repeat the [matched circuit](RING_GATE.md) with one change. When
the first sign leaves 8 and 9, keep phase tag 0 on each newly
received single. Repeat with tag 3 and with the original 4.
All choices have positive weight. Keep the half payment from 6
that equalizes the two orientations' prices. The arriving sign at
18 has price 4 at tick 32. The single at 9 has price 18.5 at tick 2.
Start the reader at 2 with its first question, still at price 19.

1. Match a load question between 9 and 18 immediately following
   both local lists. Keep the fair setting that holds the sign
   if the comparison is affordable. Retain **both** answers of
   each participant. Price, load and edge reading stay fixed.
2. The next question at 9 is the first at 2, an offer to pay a
   half from 9 to 2. Home 2 receives it exactly when both are
   ready. Count a failure even if 2 receives no tick.
3. Repeat through 8 to 3 with the same clock counts. At each
   price compare the two orientations on the same detector.

| Single tag | Price at 18 | Recipient | Forward | Reverse |
| --- | ---: | --- | ---: | ---: |
| 0 or 3 | 4 | 2 | .12314204 | .12307439 |
| 0 or 3 | 4 | 3 | .12307439 | .12307439 |
| 4 | 4 | 2 | .13312114 | .13312114 |
| 0 or 3 | 4.5 | 2 | .12313996 | .12313996 |

These are conditional probabilities of the free lottery on
the listed offers, summed over the four replies on each. No
sampling resolution is claimed. The circuit histories are rare.
Neither recipient uses the signed edge value, the contact's
eligibility flag or a detector tag from the first offer.

## 1 · A prediction from a separate calibration

Use all single loads and blank edges. At 9 measure the marginal
ready probabilities $p_0,p_1,d$ on sharp inputs $e_0,e_1,e_4$ at
18.5 reserve. On a fresh $e_0$ measure $p'$ after an accepted
quiet turn with 18 of the given setting. At 9 these give
.314664, .334958, .370603 and .315969. At 8 the turn fixes the
ground ray and $p'=p_0$. A price-19 upper hand gives $u=.359201$.
Write $q$ for 18's ready probability at the test price.

Tag 0 or 3 puts equal weight on $e_0$ and $e_3$. Both components
survive the hold within their respective blocks. Without a turn,
summing the answers of the first comparison preserves the mean
ready probability $(p_0+d)/2$. If the alternative move is
affordable, the two ready answers permit a turn. Only the
ground component can then change its readiness. Thus the
arrival probability at 2 is

$$
 u\left[\frac{p_0+d}{2}
 + A\frac{q p_0}{2}(p'-p_0)\right]
$$

where $A$ is one for affordable and zero for refused. With tag 4
the probability is simply $ud$. The executable checks both
formulas against all joint branches within $10^{-12}$. It also
checks the prediction restricted to two ready answers on the
hold. At 9 the subsequent ready probability on that selection is
.34551614 versus .34491687. This is a different denominator.

## 2b · What the observers share

The offer links 2 and 9 to the hold. Only 9 needs to order
them. At price 4 an earlier forward circuit makes 18 to 9
affordable while reversing the circuit makes it unaffordable.
Reversing both signs keeps the result. At 4.5 both directions
are affordable. The two ports respond differently even when the
permitted exit switches at each.

On the all-upper preparation, a sequence of reserve offers alone
has the same answer law on the two matched price lists. The
hands remain in the upper block with common readiness at each
price, and those offers never consult the edge directions.
The signal here requires a load contact with a signed neighbour.
It is consistent with a local directional memory and the native
turn. No independently propagating field or common gravitational
clock follows from this comparison.
