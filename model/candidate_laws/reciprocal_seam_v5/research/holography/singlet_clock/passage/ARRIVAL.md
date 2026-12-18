# Can the whole charged packet cross freely?

**2a · The complete first arrival loses its clock signature.**
Release the [two stations](README.md) together with no wait,
intermediate detector or pulse. At the first full arrival,
all nine charged sites are in the receiving station.
The probability is between $4.03$ and $4.08$ times $10^{-25}$
given preparation. Of the original two-line subspace,
the receiving state has weight .012 to .061. None of the
28 correct dates passes the [early test](SCORING.md)
after allowing for five ordinary lists of internal motion.

One prescribed phase correction per internal cut changes
the weight to above .9995. All 28 dates then pass at the
level of calculated probabilities. The correction leaves
the arrival probability unchanged for every input. Both
results are calculations of a rare branch. The separate
[charge experiment](README.md) includes the much more
frequent outcomes at a single home.

[Plan](ARRIVAL_PLAN.md) · [Calculation](wave.py) ·
[Ten-home control](free.py) · [Checks](test_arrival.py)

## How to reach the second station first

Follow just the occupied mask. Number the occupied ranks $i$
and the initial neutral ranks $j$ from zero, separately.
An exchange of two occupied names may change a charge but
leaves this mask unchanged. To put all occupied sites on
the right, rank $i$ must pass neutral $j$ on contact $i+j$.
The first such crossing must follow both the first crossing
of $i+1$ past $j$ and that of $i$ past $j-1$ where present.
Take the next available contact time. Reversing the argument
from count 36 gives the latest possible last crossing.
The calculation gives identical lower and upper times
for every pair. No reverse crossing fits. The following
table lists the unique times with $i$ increasing downwards.

    21 22 23 26 29 30 31 32 34
    18 19 22 25 26 27 28 30 33
    15 18 21 22 23 24 26 29 30
    14 17 18 19 20 22 25 26 27
    13 14 15 16 18 21 22 23 26
    10 11 12 14 17 18 19 22 25
     7  8 10 13 14 15 18 21 22
     4  6  9 10 11 14 17 18 19
     2  5  6  7 10 13 14 15 16

The complete mask first arrives at count 34. Counts 35 and
36 keep it. There is one crossing history for the mask.
All exchanges between occupied sites within that history
remain coherent. We ask the terminal question at count 36.

## What happens to the charge alternatives?

A logical bond $i$ separates occupied ranks $i$ and $i+1$.
Write $D_i$ for the squared field at that cut divided by
108, $S_i$ for their exchange and $g=\pi/4$. On an isolated
station a bond acts once in each four-count list, at
zero-based slot $p_i$. Collect the other three price counts
after that exchange into

$$
 B_i=e^{-3i_{\rm m}D_i}\exp[-i_{\rm m}(D_i+g(I-S_i))],
 \qquad F_p=\exp[-i_{\rm m}\sum_i p_iD_i],
$$

where $i_{\rm m}$ denotes the imaginary unit. Only the
exchange at $i$ can change $D_i$. Hence the complete list
is $F_p^{-1}W F_p$, where $W$ applies the $B_i$ in time
order. The conjugation puts $p_i$ spectator counts before
the exchange and $3-p_i$ after it.

There are ordinary exchanges only before or after passage
on each logical bond. Write $P=W_{\rm before}F_p$ and
$Q=F_p^{-1}W_{\rm after}$. The 40 ordinary exchanges in
the combined word agree with five isolated lists after
commuting disjoint letters. Check the subword on each pair
of adjacent bonds. These fix the order of every pair of
dependent occurrences, counting repetitions in order. Any
two linear orders of these occurrences can be matched by
successively bringing the first required letter forward
across independent ones. Thus $QP=U^5$ for isolated list
$U$. There are also exchanges at the same time on disjoint
bonds. They commute under the same argument.

**Price in transit.** Each internal cut pays its price once
per count. A neutral between its two occupied ranks gives
one extra copy of that field. In a crossing with a neutral
the move amplitude includes half the old and half the new
price. Thus the extra count for neutral $j$ at cut $i$ is
$t_{ij}-t_{i+1,j}$, including both half counts. Each row
difference sums to 20. The total is 56 per cut. Five
ordinary lists account for 20 of these. To locate the
remaining 36, on each cut count the spectator prices up
to its last ordinary exchange before the front and back
from the end to its first ordinary exchange afterwards.
Their slots are the same as in the isolated lists.
Every additional price lies between these exchanges
where the logical field is unchanged. The conjugations
also cover empty prefixes and suffixes.

For a fixed layout let $w_r$ be the [two-name rate](GUIDED.md#what-the-controls-do)
at occupied rank $r$. On this crossing the move coefficient,
apart from the counted prices, is
$i_{\rm m}\exp(-i_{\rm m}g)g\sin(w_r)/w_r$.
Each rank crosses nine times. Up to the common exterior
phase and the constant move phase the terminal map is

$$
 Q\,\operatorname{diag}\left[
 e^{-36i_{\rm m}\sum_iD_i}
 \prod_{r=0}^{8}\left(g\sin(w_r)/w_r\right)^9
 \right]P.
$$

The [calculation](wave.py) retains both common phases.
It compares the map on both input columns and both
reference lines with a separate product of Collider
columns over 7,560 ordinary names. The maximum amplitude
error is below $10^{-11}$ **after** multiplying by
$2^{81/2}$. The independence of the arrival probability
from the extra phase follows from unitarity of $Q$.

The compensated run applies $\exp(36i_{\rm m}D_i)$ to
physical link $i$ just after the prescribed time
$t_{i+1,0}$. Its field then equals the logical field on
the successful histories. Apply the operation on all
copies at that time, without observing the crossing.
It is an extra local control. The unassisted measurement
provides no such cancellation.

## Shorter independent control

Use the [original ten homes](../../../../openwave/baryons/GUIDE.md),
the original two launches per offset and a single neutral at
the right end. The first possible arrival on the left has
crossings at counts 3, 6, 9 through 15. Count 16 keeps that
mask. Propagating all ten neutral positions and every sharp
name, including all failures, gives a success probability
of .001947 to .001950. The before and after slot patterns
differ here. The same adjacent-letter check gives
$U_{\rm right}QP=QP U_{\rm left}$. The extra price is
four counts per internal cut. In detail the pre-crossing
slot on cut $i$ would next occur at $t_i$, the crossing of
rank $i$. The last pre-exchange is at $t_i-4$. The first
post-exchange is at $t_{i+1}+4$. Across the gap, the
extra neutral contributes $t_i-t_{i+1}$ counts. The
resulting eight counts exceed the ordinary four by four.
At the ends extend the slot lists formally as in $F_p$.
The exterior fields contribute 1.5 left and 2.5 right
price counts.

The measured charge probabilities after arrival differ by
over .05 on at least one early question between the two
instruments at either offset. The two-line weights are
.678 to .745 without compensation and above .9997 with
it. This checks the mechanism on an independent guide.
A response to source timing can persist even when this
two-line weight is small. A measurement of the source
period alone cannot establish an intact clock in flight.
