# A curved 3+1D chart for observer 8's measured responses

**[Six new ordinary histories](windows/SINGLE.md)** test predictions
of four noisy readings at 8. [Separating the loop sample from the
transfer](windows/COMPOSE.md) limits the interpretation of first
changes as a causal boundary.

**Scope after subdivision.** The point timing below works on 20
homes. [Adding a loop detector](depth/README.md) exposes an
ambiguity between depth and detector response. [On 80 and 320
homes](refinement/README.md) the point model fails. A geometric
past still suffices for [conditional meter reconstruction](refinement/EVERY.md).
The [later launch](refinement/BUDGET.md) constrains curvature on
80 homes under explicit optical assumptions.

**Observer 8 can predict which write first registers a distant
change.** A curved three-dimensional chart centred on its detector
predicts all 58 times on two signs of 29 different preparations.
The same rule gives 1,740 of 1,740 off-site times across all the
detectors. A repeat on a different opening gives 348 of 348.
A [six-contact inequality](Hexagon.lean) rules out every direct
Euclidean placement with the common timing convention, in any
dimension.

**[On one ordinary history](ONE.md)** the same receiver can hide
every closing value and reconstruct all 23 readings at 8–18 with
the chart and supplied field transfer. The comparison works on
140 of 140 active writes across 32 openings.

**Depth and gravity remain open.** The round two-dimensional surface
and a relay on the comparison graph also give every time. A curved
3+1D continuum with expansion describes the response times under the
conditions below. A static one and a contracting one work equally
well. The Einstein tensor of each description can be calculated.
No source or expansion rate has been recovered from those times.

[Plan](PLAN.md) · [Acquisition](acquire.py) · [Receipts](response.json.gz) ·
[Tapes](response.npz) · [Reader](read.py) · [Per-source times](read.json) ·
[Second opening](replica/PLAN.md) · [Second receipts](replica/response.json.gz) ·
[Second tapes](replica/response.npz) · [Cycle results](replica/read.json) ·
[Scale comparisons](expansion.json)

## 1 · What ran

Use the twenty-home sphere with ordinary random opening 202612769.
The opening was selected for having 23 active writes. Shift both
first offers on one contact by the same amount, +0.001 or −0.001.
The incoming difference and winning side stay fixed. The powered
entrance angle can change because it also uses the sum. The
result propagates through the loop and link update. Run the
[actual Latch repair](../law.py) from initialization to settlement,
matching all other input streams. No evolution is calculated by a
geometric surrogate. The geometry predicts the results separately.

The unmodified control exactly reproduces the existing delivery.
The primary comparison uses 61 settlements, 1,403 active writes
and 1,220 receiver receipts. The delivered load words, appointments
and hand signs agree throughout. Both legal schedules give identical
journals per run. The [first pilot](pilot/README.md) used the wrong
displacement unit. We retained it separately and corrected the
input scaling before the primary comparison. The timing rule, its
parameters and the threshold were fixed before the pilot. The
primary results therefore repeat a known pattern at a smaller input.

## 2a · One local detector

Home 8 reads the closing value at its contact with 18, edge 23. For
each altered opening, take the first active write where its absolute
difference from the reference exceeds $10^{-10}$. The detector uses
one scalar trace, a matching reference and the identity of the
preparation. It needs no closing values at other homes. The supporting
measurements are delivered after settlement. The label of an origin
write is distinct from the time a copy arrives.

| First response at 8 | Write 1 | Write 2 | Write 3 |
| --- | ---: | ---: | ---: |
| Predicted and read | 16 | 32 | 10 |

All 58 times persist at $10^{-12}$ and $10^{-8}$. Over the full
sphere the chart misses 42 of 1,740 at the less sensitive $10^{-8}$
threshold. At $10^{-12}$ it misses none. Rolling the assigned source
labels by one misses 22 of 58 locally and 916 of 1,740 overall. These
are paired simulator responses using matched noise. One unperturbed
history alone cannot supply the differences. The experiment does not
establish how well an observer with fresh uncontrolled noise could
detect a pulse, or that an observer can choose these inputs unaided.

## From two angles to a three-dimensional position

Use one period $\gamma=\pi/(6\log3)$ on 8's recording clock as the
time unit. Assign launch just before write one, with one period
available through its close. Assume a common cadence and no extra
processing delay. For the travel interpretation identify first response
with the first sample at or after direct arrival, and set speed to one.

The source geometry comes from the angular frame of the delivered
[contact matrix](../CONES.md). Normalize the sum of the two endpoint
vectors to obtain the unit direction $n_i$ of contact $i$. Place
the directions on a unit three-sphere at

$$
 P_i=(\rho n_i,\sqrt{1-\rho^2}),\qquad \rho=0.98 .
$$

The normalized spatial curvature radius in the static chart is
$a=1/1.07$. Write $\psi_{ij}=\arccos(P_i\cdot P_j)$. Use geodesic
polar coordinates centred at $o=23$. The observer assigns each
contact the range $a\psi_{oi}$ and the bearing given by the direction
of $P_i-(P_i\cdot P_o)P_o$ in its tangent space. These are three
ordinary local coordinates after choosing the orientation of the
observer's axes. The [record](read.json) includes their Gram matrix,
independent of that orientation. The three singular values of the
coordinate array are 5.40, 5.21 and 3.86. The third direction in this
choice is **supplied by the latitude**. Responses have yet to
distinguish it from an equator.

In these coordinates the spacetime line element can be written

$$
 ds^2=-dt^2+a(t)^2[d\psi^2+\sin^2\psi\,d\Omega_2^2].
$$

A static chart predicts write $\lceil\psi_{ij}/1.07\rceil$.
For this latitude, the local readings permit an angular speed
per period from 1.02418 to just under 1.19999, rounded.
The forward model was chosen with knowledge of the angular layout
and pentagonal coupling. It did not use the changed readings.

### What the observer can reject locally

In the supplied angular layout source 2 is at angle $\pi/3$
from the detector and registers in write one. Source 19 is at
$4\pi/5$ and registers in write three. On a flat sphere of stations
with direct chords, the first requires radius $R\le1$ and the
second $R>1/\sin(2\pi/5)>1$. For round positive curvature let
$\Delta=1/a$. The angular distance between two contacts of separation
$\theta$ is $2\arcsin(\rho\sin(\theta/2))$.

Within this static round latitude family, the write-two arrival at
$\theta=2\pi/5$ gives $\Delta<2\pi/5$. Thus
$\rho/2\le\sin(\Delta/2)$ and
$\rho\sin(2\pi/5)>\sin\Delta$ by the first two sources. Combining
gives $\cos(\Delta/2)<\sin(2\pi/5)$ and $\Delta>\pi/5$.
Hence the conditional sectional curvature in period units obeys

$$
 \pi^2/25<K<4\pi^2/25 .
$$

These bounds apply to the chosen direct travel model. A delay or
threshold mechanism could invalidate the conversion of bins to ranges.

## 2b · A test independent of the angular frame

Observer 8 can also read the reports of the other homes. After
examining the first history, take the cycle of contact numbers
**23, 2, 1, 18, 10, 11**. Freeze that choice and repeat on 202612742
with its different random opening. All 13 complete settlements reach
20 active writes, with 260 receiver receipts. The first three writes
match their control in load words, visit order and signs. All 348
off-site predictions agree on that opening even at $10^{-8}$.

On **each** opening all 24 directed, signed side probes register
within one period. All 12 opposite probes take more than two.
Both statements survive the three thresholds. In the first
opening two opposite responses fall below the coarsest threshold
on write three. Both are resolved on write three at the primary
threshold.

Allow arbitrary fixed offsets on the station clocks. A path taking
time $D$ must obey $D\le1+x-y$ and $D\le1+y-x$ on a side. On an
opposite pair both inequalities reverse strictly with 2 in place
of 1. The resulting bounds are $D\le1$ and $D>2$.
For any six Euclidean points in cyclic order,

$$
 \sum_{i=0}^2 \|p_i-p_{i+3}\|^2
 \le 2\sum_{i=0}^5\|p_i-p_{(i+1)\bmod6}\|^2 .
$$

The left side would exceed 12 and the right side would be at
most 12. [Lean proof](Hexagon.lean). This excludes direct Euclidean
distances at a common speed even if the angular assignments are
discarded. By [Reshetnyak majorization](https://anton-petrunin.github.io/book/arXiv.pdf#page=141)
the same contradiction applies in a complete CAT(0) space. A
Euclidean majorizing polygon would preserve the side lengths and
have at least the measured opposite distances. The comparison
leaves relay paths, other topologies and timing rules open.

## Which gravity would the chart predict?

Retrospectively take $a(t)=e^{Ht}/1.07$ with $H=-0.01,0,+0.01$
in inverse periods. The first integer $j$ with
$\int_0^j dt/a(t)\ge\psi_{ik}$ predicts the measured arrival.
[All three fit](expansion.py). In the expanding example a fixed
comoving ball grows by 9.42 percent in three periods. In the
contracting example it loses 8.61 percent. These are alternative
inferences from identical timings. They are distinct from the
growth of a survey as more reports arrive.

For these constant $H$ examples the orthonormal Einstein tensor is
$G_{00}=3(H^2+a^{-2})$ and $G_{ii}=-3H^2-a^{-2}$. The expanding and
contracting examples give the same tensor at launch. A calibrated
comoving emitter over a three-period flight would instead give
$1+z=e^{3H}$. No such frequency comparison was recorded in this
experiment. Deriving stress from this metric would supply the answer
that [OPH's independent source comparison](../crossing/CENTRE.md)
must test.

A round two-sphere at $\rho=1$ gives the same timing bins.
So does counting one step per shared pentagon. The graph account
uses the actual range of the field update. No physical continuum,
third direction or gravitational source is forced by these times.
The [journal-order chart](../crossing/ORDER.md) concerns a different
observable. Counting imports would miss some influences.

This approach borrows the idea of recording first arrivals from
[Hintz and Uhlmann](https://arxiv.org/abs/1705.01215) and comparing
light-cone cuts from [Engelhardt and Horowitz](https://arxiv.org/abs/1605.01070).
Their inverse problems require hypotheses and data beyond these
discrete responses. This experiment does not invoke a uniqueness
theorem from either paper.

## Reproduce

~~~sh
p=model.candidate_laws.unison_latch.light
python -m "$p.acquire" ../large-defect-collider
python -m "$p.read"
python -m "$p.replica.acquire" ../large-defect-collider
python -m "$p.replica.read"
python -m "$p.expansion"
python -m pytest model/candidate_laws/unison_latch/light
cd Lean && lake env lean ../model/candidate_laws/unison_latch/light/Hexagon.lean
~~~
