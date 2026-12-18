# How far apart could two homes have been?

**Homes 313 and 318 on L2-6093 constrain their earlier
separation to at most 1.266% of the horizon radius** in
the comoving reading below. The bound tolerates different
clock offsets, different rates and arbitrary delays. Each
clock must cover no more optical distance per write in a
later window than on average in its own earlier interval.

If one unresolved choice costs one bit on the proposed
physical boundary, its area would require at least 7.289%
of that radius, rounded to the nearest 0.001%. Those
assumptions conflict. The upper bound needs no area cost.
Neither comparison measures a positive expansion rate.

[Plan](EXCHANGE_PLAN.md) · [All 305 ordered pairs](exchange_range.json)
· [Range calculation](exchange_range.py) · [Independent checks](test_exchange.py)
· [Finite implications](Exchange.lean) · [Timing the hands separately](EXCHANGE.md)

## Replay the comparisons

From the theory repository root run
~~~
python -B -m model.candidate_laws.unison_loom.exchange_view loom-exchanges.html
~~~
Open the file offline. Choose a sphere and a pair.
The [reader](exchange_view.py) shows each contact in the
order of the comparison. Reverse the choices, relax the
clock condition or remove the cost. The two late directions
have separate witnesses. Their order on the page implies
no order between remote events.

## 1 · What changed a received load?

Use four fully settled, randomly initialized 320-home
[Loom histories](manifest.json). Their manifest SHA-256 is
~~~
e3258697510fb6aa50601e39b25d72e198b694b72623e49ffa0cb7fb54b80902
~~~
Receivers 0 and 319 have matching active records. Each
home numbers its own active writes starting at one. The
two sides identify their meeting by the same seam and
occurrence and agree on the exchanged amounts. The
[earlier calculation](RIM_RANGE.md) supplies three kinds
of comparison. Keep the settings and reverse one odd
split, propagating the changes to the incoming load.
Only the ordinary column was recorded.

| Choice at home | Write | Partner in choice | Read at home | Write | Ordinary | Reversed |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 318 | 4 | 319 | 313 | 5 | 0 | 1 |
| 313 | 8 | 82 | 318 | 8 | 1 | 0 |
| 313 | 162 | 315 | 318 | 163 | 1 | 0 |
| 318 | 162 | 306 | 313 | 162 | 0 | 1 |

Each read in this table uses seam 111. At its write 4,
313 has already met 318 before the first choice. Both
alternatives admit its local record through that write.
The discrepancy rejoins on the next pass. At write 8 a
fresh comparison at 313 affects what 318 receives. At
162 a later choice at each home affects the other. Those
last two changes are tested separately.

Use the earliest outward comparison from the listener
after its unresolved record. Find a later window of
one or two writes covering both directions. Keep the
smallest bound below for each ordered pair on each
sphere. The [second implementation](test_exchange.py)
reverses the choices in disjoint contact layers, verifies
the incoming values and checks the earlier causal paths.
For all 21 pairs in the single-write selection it also
changes the two late choices together. The same contact
then admits all four combinations of the two incoming
loads. These are controls on the calculation.

## 2a · What counts as a signal?

The measured facts are the settings, loads and local
ordering. To use the bound, suppose a comparison result
becomes available locally after the sender's preceding
write and must reach the other home by the receiving
write. In particular, the receiving home cannot have
the answer in advance. A distributed measurement or a
prearranged answer can evade this timing premise. The
comparison does not require that every absent reference
mean spacelike separation. A hand need never fly between
the sites.

## 2b · A distance bound with unknown waits

Give the homes fixed comoving positions in a spatially
flat expanding description with a finite remaining
light range. The [expanding branch of the spacetime paper](../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L2010)
is one example. The remaining comoving light distance
at an event is the integral of \(c\,dt/a(t)\) from
that event to the future end. Normalize it to one at
listener D's early record w. A separation d in these units
equals physical separation divided by the physical horizon
radius at that event. All the times used below belong to
events on the two named clocks.

Let C be the partner. Its first receipt of the outward
comparison at u has remaining light distance \(c_0\).
Causality gives \(c_0+d\le1\). Let s and t delimit
the later window by local write numbers. Denote the
remaining distances at D by x and y at those endpoints,
and at C by U and V. The two late comparisons give
\[
 d\le x-V,\quad d\le U-y,\qquad
 2d\le(x-y)+(U-V).
\]
The sums use only intervals on one clock at a time.
Waiting can use some of each allowance. It cannot enlarge
it. Neither synchronization nor immediate replies enter.

Write \(m=t-s\), \(l_D=s-w\), \(l_C=s-u\). Suppose
the mean optical interval per write during the late
window is at most F times the earlier mean at each home.
For D we have \(l_D(x-y)\le Fm(1-x)\).
For C replace the earlier total one by \(c_0\).
The two fractions and the resulting bound are
\[
 A=\frac{Fm}{l_D+Fm},\qquad B=\frac{Fm}{l_C+Fm},
 \qquad 2d\le A+B(1-d),\qquad
 d\le\frac{A+B}{2+B}.
\]
The default \(F=1\) follows if each home has its own
constant proper period and the scale never decreases.
Only the two mean comparisons are needed. For a steady
proper period in the expanding de Sitter chart the
remaining distance instead scales by a fixed factor
\(q\in(0,1)\) per write. Then each fraction is at most
\[
 \max_q q^l(1-q^m)=
 \left(\frac l{l+m}\right)^{l/m}\frac m{l+m}.
\]
Maximize separately at \(q^m=l/(l+m)\). The two q values
need never agree. The [tests](test_exchange.py) check the
first bound with rational arithmetic and the latter by
independent optimization. [Lean](Exchange.lean) checks
the first implication and the 313 example given the
inequalities. The geometry and the exponential maximum
are separate arguments.

| History | Ordered pairs | D and C with smallest first bound | Earlier counts | Late width | Upper bound, F = 1 | Exponential upper bound on that pair |
| --- | ---: | --- | --- | ---: | ---: | ---: |
| L2-6093 | 109 | 313 and 318 | 157, 153 | 2 | 1.266% | 0.471% |
| L2-7093 | 59 | 69 and 118 | 78, 74 | 2 | 2.533% | 0.952% |
| L2-8093 | 66 | 27 and 26 | 56, 53 | 2 | 3.480% | 1.318% |
| L2-9093 | 71 | 89 and 306 | 31, 30 | 1 | 3.125% | 1.180% |

Upper limits in the table round outward. On L2-6093,
\(w=4,\ u=8,\ s=161,\ t=163\). Allowing F to grow
weakens the first bound. Without a timing comparison
only the earlier reach constraint \(d\le1\) survives
from this calculation.

### How much information could that boundary carry?

Use the [conditional area comparison](RIM_RANGE.md#what-the-expanding-interpretation-predicts).
If a round physical boundary centred on D excludes C at
the early event, costs k bits for the unresolved choice
and has nonnegative overhead, then \(k\le B_H d^2\).
The small-sphere extrapolation gives
\(B_H=320(1.6309682414)/(4\log2)\simeq188.23918\) bits.
At one bit, 132 of 305 pairs conflict for F equal to one.
Using geometric intervals at the selected windows gives
228 conflicts. The pairs share observations.

For 313 and 318, F equal to one permits at most 0.03017
bit. Geometric intervals permit at most 0.00417 bit.
To retain a full bit would require F at least 6.344 in
the first test, or at least 6239.99 bits of horizon
capacity at F equal to one. This applies only to the
selected comparison and assumptions. A local unknown
load need not cost a bit on a physical sphere. In
particular, the comparison does not determine that the
interacting homes are distinct comoving bodies. Even
within a de Sitter description a pair at fixed physical
separation has a different time dependence.
