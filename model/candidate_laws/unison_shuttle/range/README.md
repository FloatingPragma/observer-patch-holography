# How far can the other stations be on one observer's clock?

**A conditional bound follows from the order of the recorded
meetings without choosing a sphere radius.** On L2-247191,
use home 0 as the reference. Assume physical causal exchange at
each recorded comparison in a flat inertial description. On
home 0's writes 8 and 110, all 320 stations must be within
nine light-write distances. If an isolated traceless source
begins inside the first bound, over 99% of its energy must
lie **outside** the second. Massive matter, support, boundary
exchange and alternative clock readings change the conclusion.

[Plan](PLAN.md) · [Measurements](bounds.json) · [Reader](read.py)
· [Independent bit propagation](test_causality.py) · [Finite inequalities](Reach.lean)

## 1 · Which order?

Use the twelve [unmodified Shuttle settlements](../quiet/README.md).
Homes 0 and 319 recover the same active reports. From those
reports repeat the comparison for each of 320 reference clocks.
These are different choices of origin in the same shared history.
The experiment verifies two deliveries per settlement.

Three candidate interpretations give different bounds.

* **Contacts.** The output at a meeting is in the causal future
  of the preceding local events at both homes. The two outputs
  can be at different locations. Follow the actual three slots
  on each write. A local close follows all three. Both ends can
  use their results in their next comparisons.
* **Versions alone.** A close depends on its own and each
  neighbour's previous committed record. Allow just one graph
  hop per write. The eccentricity of the reference home gives
  the greatest number of hops to another home.
* **Transfers alone.** Retain local order but allow a cross-home
  connection only for a nonzero transfer.

These are physical hypotheses about causal access to inputs.
The protocols by themselves do not measure a signal speed.
Final delivery, global consent and the positions of disjoint
services in a program do not contribute any links here.

## 2a · Distance without synchronized clocks

Take one reference clock at rest at the origin of its flat
chart. Use one light-write as the unit of length. One active
write has reference modular interval $\pi/(6\log 3)$. Assume
constant conversion along this clock. Let a close at another
station have latest reference ancestor $p$ and earliest reference
descendant $f$. Its coordinate time $u$ is unknown. Its distance
is at most both $u-p$ and $f-u$. If the station has a causal
worldline, its distance at reference time $t$ is at most

$$
\max(t-p,f-t).
$$

For $u\le t$ use the first bound and add $t-u$. For $u\ge t$
use the second and add $u-t$. Minimize over that station's
closes with both ends known, then maximize over stations to
get $R(t)$. The [independent check](test_causality.py) verifies
the bound and failure of the next smaller integer for this
formula. It does not establish a tight bound over embeddings.

For each station opening find its earliest reference descendant.
The latest of those labels gives the first cut. Use the smallest of the latest ancestor
labels of all final active closes as the last cut. Every station
then has a recorded event before or at the first cut and another
at or after the last. These times use the causal interpretation
of the commitments, not a physical parcel arrival or delivery
seal. For each reference the two cuts maximize their separation
minus the two radius bounds, since $R$ is 1-Lipschitz.

## 2b · How much energy could stay nearby?

Assume symmetric conserved stress in flat 3+1D with positive
finite total energy $E$, nonnegative density, no boundary term
and finite moments about the observer. Put $I=\int |x|^2T^{00}$
and $J=\int x_iT^{0i}$. The [moment identity](../virial/README.md)
gives $I'=2J$ and $J'=\int\sum_i T^{ii}$. Let $d$ be the span
between cuts and let $r,s$ be their computed station bounds.

If all the energy is inside both bounds, the triangular time
average of the integrated spatial trace divided by $E$ cannot
exceed $2(r^2+s^2)/d^2$. For causal flux
$|T^{0i}|_{\rm vector}\le T^{00}$, the uniform time average
cannot exceed $(r+s)/d$, since $|J|$ at the ends is bounded
by $rE$ and $sE$. Both averages are one for traceless stress.

For a traceless source with causal flux, assume only
$I(0)\le r^2 E$ on the first cut. Two integrations give

$$
r^2E \ge I(0)=I(d)-2dJ(d)+d^2E
 \ge \int (|x|-d)^2 T^{00}(d,x)\,d^3x.
$$

For $d>r+s$ this places a fraction at least
$1-[r/(d-s)]^2$ outside $s$ at the later cut. The
[Lean proof](Reach.lean) checks the finite sum given these
moment and flux hypotheses. No fixed amount of energy has
been assigned to a transfer in this proof.

| Assumed causal exchanges | Reference intervals available | Incompatible with traceless confinement at both ends |
|---|---:|---:|
| All contacts | 3,840 | 3,830 |
| Previous commitments only | 2,240 | 640 |
| Transfers only | 0 | No all-station constraint |

The ten remaining contact intervals occur on 243191 and
245191. The version-only exclusions occur on 247191 and
251191. The counts are descriptive. They are not independent
samples. In the first example $d=102$ and $r=s=9$. If both
station bounds are enlarged equally, at least 42 more
light-write distances on each are needed for confinement.
Using only version dependencies gives $d=73$, $r=s=23$ and
a conditional outside fraction of at least 78.84%.

A static energy distribution at rest has zero spatial trace
and can stay put. An outward pulse from the origin at the
first cut has $I(d)=Ed^2$ and can escape. An isolated
Maxwell field is traceless, while an interacting electromagnetic
subsystem need not be separately conserved. A Coulomb tail can
invalidate the finite moment assumption. No bound here locates
the energy without the initial condition. Escape from a set of
stations, growth in surveyed range and expansion of distances
between bodies are distinct readings.

~~~sh
python -m model.candidate_laws.unison_shuttle.range.read
python -m pytest -q model/candidate_laws/unison_shuttle/range
(cd Lean && lake env lean ../model/candidate_laws/unison_shuttle/range/Reach.lean)
~~~
