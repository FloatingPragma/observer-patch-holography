# Can Shuttle receivers describe a moving three-dimensional source?

**A localized conserved current predicts the measured flux
differences in each of 24 histories.** The comparison uses
every active cut with a following opening. The
records also admit a network explanation. A positive curvature
bound needs an independent identification of these readings
as physical flux and an equation connecting stress to gravity.

[Plan](PLAN.md) · [Reader](read.py) · [All histories](current.json) ·
[Checks](test_current.py) · [Geometric construction](../../unison_spindle/three_station/CURRENT.md)

## 1 · Where the motion comes from

Take the [sealed deliveries](../records.py) to homes 0 and 319
on the eight quiet L2 starts and both [relay settings](../relay/PLAN.md).
These are repeated settings on eight starts. A local active
write has reference modular interval $\pi/(6\log 3)$.

Reconstruct each write from that write's posted slots at both
ends. Peel mutually last contacts into disjoint layers and read
them in forward order. Check all inputs and outputs through
consent. Track signed charge equal to load minus one. A single
can exchange with a discrepancy. Opposites meet and disappear.
End individual identification at any meeting of discrepancies.

| Setting | Active writes | Exchanges with singles | Opposite pairs lost | Smallest dynamic lower limit |
|---|---:|---:|---:|---:|
| Quiet | 647 | 13,904 | 332 | 0.18761 |
| Relay A | 755 | 14,940 | 332 | 0.16924 |
| Relay B | 857 | 15,034 | 332 | 0.19710 |

## 2a · A held-out detector

A closing report changes future priorities. Read the next
opening average $Y_t$ after each write except the last.
The [relay intervention](../law.py) interchanges selected offers,
leaving their mean unchanged. The [choice of routes](../relay/prepare.py)
uses transactions, slots and comparisons. Under the ideal
Gaussian instrument, conditional on the starts, opening
contrasts and closing noises, following opening errors retain
variance 3 independently on the edges. No pooling or
independence across settings enters the limits.

For signed incidence $D$ positive at the lower home, the
[central balance](../../unison_loom/BALANCE.md) predicts
$D Y_t$ with mean $q_t-q_0$ and covariance $3DD^\top$.
The reader verifies charge continuity against all transfers.
The [flux test](../../unison_spindle/three_station/current.py)
whitens 319 components on each cut and fixes unit gain.
Upper tails are 0.04386 to 0.97477. The smallest log likelihood
advantage over a one-write delay exceeds 74 natural units.
This particular detector sees no circulation at fixed enclosed
charge. It cannot identify the relay path by itself.

Remove each home's static offset with $w_t=q_t-\bar q$,
centred over the measured cuts and scaled to
$\sum_{t,i}|w_{ti}|=1$. For $y=\sum_t w_t^\top D Y_t$ the
variance is $\sigma^2=3\sum_t\|D^\top w_t\|^2$.
Each $y-5\sigma$ exceeds 0.169. The largest absolute residual
from the transaction prediction is 1.65 standard errors.
These exploratory bounds concern detector noise only.
If every noiseless home signal spanned at most 0.338,
subtracting its midrange would give $y\le0.169$ in expectation.
The limits therefore resolve a change somewhere in each
history without locating one particular source.

## 2b · What a three-dimensional view adds

In the [supplied chart](../../unison/round_screen/geometry.py)
let $n_i$ be the normalized face centre. Receiver $a$ assigns
$X_i=\rho(n_i-n_a)$. Changing receivers translates the view.
Give the 10 to 16 layers of each write equal durations and
align write labels. No clock comparison fixes that choice.

Use straight segments for transfers and waits at the homes.
Opposites meet halfway in half a layer. Incoming and outgoing
charge agree at every junction, giving a conserved worldline
current within the interval. Spatial smoothing inside
$0.005\rho$ preserves continuity. Distinct stations are at least
$0.155\rho$ apart so apertures of radius $0.02\rho$ isolate
each station at the cuts. Gauss's law in this construction
gives the observed differences in units of a supplied charge.

With light speed one and $\rho=1/32$ in active write units,
the speed bound is below 0.093. For a hand crossing distance
$d$ in duration $s$ carry $s-\sqrt{s^2-d^2}$ through the actual
swaps. Opposite pairs have no hand swap. Every moved hand
has a sign and reset at the end of that write. The
[unitary comparison](../../unison_spindle/wall_clock/DEPTH.md#from-all-recorded-moves-to-a-bound-on-any-sign-test)
bounds the change of any active sign decision probability by
0.70 times the Euclidean norm of the accumulated losses, below
0.01283 on every history for the nominal calibrated branch.
This exhibits an admissible small scale. It gives no measured
depth, radial force or independent velocity calibration.

## What would require gravity?

Suppose the same readings are changes of closed electric flux
in units $e>0$ through apertures of area at most $A$.
The resolved variation requires $|E|\ge0.169 e/A$ somewhere.
With ordinary Maxwell stress, other stress nonnegative on null
directions, positive coupling and the [null balance](../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L2768),
the six axial null contractions imply at least one ray with

$$
\mathrm{Ric}(k,k)\ge \frac{2\kappa}{3}(0.169e/A)^2>0 .
$$

The [finite inequality](../../unison_spindle/three_station/Transit.lean)
excludes an exactly flat coupled core under those assumptions.
The kinematic construction can still be an approximation.
The records leave the area and coupling uncalibrated. The
[work comparison](../arrivals/README.md) leaves open the source
paying for the transfers. Neither a conserved total stress nor
the [Einstein premises](../../../../Lean/ObserverPatchHolography/EinsteinBranch/Composition.lean#L64)
follow from charge conservation. An independent beam-area or
free-probe response to the same source would test the geometry.

## Replay from the repository root

~~~sh
python -m model.candidate_laws.unison_shuttle.current.read
python -m pytest -q model/candidate_laws/unison_shuttle/current
~~~
