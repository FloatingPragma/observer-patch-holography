# Can localized charges account for the flux readings in a three-dimensional view?

**A conserved current can. Its gravity is still missing.** In four
complete L3 histories the same simple rule predicts the closed electric
readings at each write. There is a conditional 3+1D description in terms
of localized charges. The same predictions work on the network alone.
The observations leave the spatial scale, mass and equations of motion
of the proposed particles unresolved.

[Reader](current.py) · [Results](current.json) · [Checks](test_current.py)
· [Single tracks](matter/TRACKS.md) · [Motion](kinetics/README.md)
· [What this would require of gravity](#the-gravity-test)

## 1 · Start with the same delivered comparisons

Use the [four unmodified L3 histories](REPLAY.md). Homes 0 and 1279
read the transactions through consent. On L3-1804 the [three stations](owners.json)
independently recover the same active record. Keep their reference
clock $\pi/(6\log 3)$ per local active write. No changed opening,
inferred geometry or electric value selects a movement.

At each appointment assign $q=$ load minus one. An isolated discrepancy
retains its sign with a single, whether it holds or changes hands.
Two opposite discrepancies become two singles. At a meeting of two like
discrepancies both remain present. We end both individual identifications
and make no choice of which went where. A gap in the history cannot be
bridged by matching a sign alone.

| History | Initial discrepancies | Moves | Opposite pairs lost | Left at consent | Closed flux gain ± one standard error |
|---|---:|---:|---:|---:|---:|
| L3-1804 | 382 | 14,083 | 184 | 14 | 0.9961 ± 0.0045 |
| L3-2804 | 365 | 7,439 | 169 | 27 | 0.9969 ± 0.0087 |
| L3-3804 | 364 | 10,984 | 175 | 14 | 0.9990 ± 0.0059 |
| L3-41004 | 352 | 10,758 | 169 | 14 | 0.9984 ± 0.0055 |

The count verifies continuity of this assignment. The signs and
contact rule fix its unit. A pair loss says nothing about the products
of a physical annihilation. The [single-track comparison](matter/TRACKS.md)
tests the contribution of an individual moving discrepancy.

## 2a · Instrument reserved from the paths

At each closing let $C_t$ be the edge readings and $D$ the incidence
with positive entry at the lower home. The [electric balance](../../unison_loom/BALANCE.md)
predicts

$$
 E[D C_t\mid\text{opening contrasts, initial loads, layout}]
 =q_t-q_0,\qquad \mathrm{Cov}(D C_t)=3DD^\top.
$$

The current increment is the recorded lower-home gain on each edge.
Its divergence gives the change of the charge count. The loop kick
has zero divergence. The electric reference at initialization is zero.
The calibrated independent closing errors give the covariance, even
at a stop chosen from the load path. Each closing is used once.

Drop one redundant sum, whiten with this covariance, and compare the
1,279 independent components per active write. The gain in the table
is diagnostic. The residual test uses unit gain fixed in advance.
The four upper tails are 0.829, 0.552, 0.387 and 0.692. The smallest
log likelihood advantage over the same readings displaced by one
write is 602 natural units. The same noise occurs with opposite signs
on the two copies of an edge. Treating the homes as independent would
give the wrong precision. The [independent reduction](test_current.py)
uses the other ground and solves for the corresponding edge noise.

## 2b · A construction with worldlines

Here is one effective reading of this particular instrument. Give
observer $a$ the origin. In the [supplied round chart](../../../archived_laws/unison/round_screen/geometry.py)
write $n_i$ for the normalized sum of the three corner directions of
home $i$. Assign the stations $X_i=\rho(n_i-n_a)$ in a flat core.
A change of observer translates all positions together. In this common
chart all observers agree on every relative displacement. Clock offsets
are set equal for the construction. No universal epoch is inferred.

Use the [latest legal layers](../../unison_loom/reader.py) in the recorded
local order, 13, 13, 16 and 13 respectively. Give each an equal share
of one write. This is a possible timing convention for the transfers.
The periods between appointments have no independent calibration.

* Put a signed worldline on each occupied discrepancy. During a move
  join its stations by a straight segment over the layer. Use waiting
  segments at stations for holds. For an opposite pair, join the two
  incoming lines at their midpoint in half the layer. The opposite
  endpoint charges cancel there. For like signs leave both in place.
* In units with light speed one, the greatest speed at $\rho=1/32$
  is below 0.048. This radius is one of four illustrative scales in
  the [report](current.json). It serves to exhibit a solution to the
  timing inequalities. No observation has measured that scale.
* At every junction the sum of outgoing charges equals the incoming
  sum. Hence $J^\mu=\sum q\int dX^\mu\,\delta^{(4)}(x-X)$ is conserved
  in the open observation interval. Integrate a test gradient along
  each line and the endpoint terms cancel. Static continuations at
  the two ends are possible for this construction only. They supply
  no evidence about persistence beyond the records.

A smooth positive unit-integral spatial kernel of radius less than
$0.005\rho$ can replace the point measures. Translation commutes
with differentiation, so continuity still holds. At each close, a
sphere of radius $0.02\rho$ around a station encloses just its assigned
charge, if any. The smallest distinct centre distance exceeds
$0.069\rho$. In rationalized Maxwell units Gauss's law gives the
difference of the total electric flux through this sphere from its
initial value as $e(q_t-q_0)$, where $e$ is a supplied nonzero
charge unit. The initial subtraction requires no fictitious compensating
matter. For example, in flat space one can start with the Coulomb
constraint for the smoothed initial charges and use the conserved
current in the Maxwell evolution. Taking a divergence preserves
that constraint. Only the closed flux differences are tested.

Identifying the three-edge sum with this flux difference is a detector
hypothesis. The construction does not predict all six Maxwell components,
the edge circulation, a stress-conserving collision process or a
solution across the outer wall. A description in terms of a sequence
of local transactions has the same tested readings. Station locations
lie on a translated sphere. The data have yet to resolve independent
radial motion. A particle moving on this network has no measured
rest energy, free dispersion or established three-dimensional inertia.

### Clock check on the same motion

On each exchange the assigned duration is $s=1/(\text{layer count})$.
For a straight segment of length $d$ a transported hand loses
$s-\sqrt{s^2-d^2}$ relative to the stationary turn. Keep the
[closing-frame calibration](../wall_clock/README.md#the-stationary-reference-at-the-closing).
Transport a separate sum of losses with each hand, checking that
every moving hand is read at the end of that write. Opposite pairs
make no hand swap under the [law](../../unison_loom/law.py).

By the [unitary comparison](../wall_clock/DEPTH.md#from-all-recorded-moves-to-a-bound-on-any-sign-test),
the change in probability of **any** decision on the active signs
is bounded by $0.70\sqrt{\sum_i \mathrm{loss}_i^2}$ for the nominal
Spindle branch. The spectral span is below 1.40. This bound is
conditional on the same settings and ideal calibrated detector.
At $\rho=1/32$ it is below 0.008 on each complete history, separately.
The signals would be largely insensitive to this choice of slow
motion. The small scale is a freedom in the interpretation. It does
not emerge from a measured travel speed. The hand resets at a read.
Persistence of charge does not give the charge a continuous phase.

## The gravity test

First remove an arbitrary static offset at each home. Set
$w_{it}=q_{it}-\overline q_i$ with the average over the active closes
and $N=\sum_{it}|w_{it}|$. Use

$$
 y=\sum_t w_t^\top D C_t/N,\qquad
 \sigma^2=3\sum_t\|D^\top w_t\|^2/N^2 .
$$

| History | $y$ | $\sigma$ | $y-5\sigma$ |
|---|---:|---:|---:|
| L3-1804 | 0.621 | 0.0181 | 0.530 |
| L3-2804 | 0.583 | 0.0250 | 0.459 |
| L3-3804 | 0.618 | 0.0216 | 0.509 |
| L3-41004 | 0.535 | 0.0211 | 0.429 |

One contrast deserves caution. On L3-41004 the transaction
prediction is 0.5998, so the closing measurement falls 3.08
standard errors below it. After seeing this residual we repeated
the test with the average of the two next openings, omitting
the last close and recentering the weights. That instrument
gives 0.5811 ± 0.0211 against 0.6000. All four next-opening
contrasts are within 1.19 standard errors. They reuse the same
histories. Keep the original discrepancy when judging the
precision of the response.

Under the stated conditional Gaussian instrument each lower limit
has one-sided tail below $3\times10^{-7}$. These limits are exploratory
and omit calibration errors. Use the conservative common value 0.42.
If at each home the noiseless readings spanned at most 0.84, subtracting
the midpoint of that home's range would bound the weighted mean by
0.42. Thus the comparison resolves a change somewhere without knowing
any static background. It does not locate that change at the selected
relay or prove it belongs to one particle.

Now assume the same readings are physical electric flux differences
in units $e>0$ through closed apertures of area at most $A$ in the
core. Some aperture at some time must have absolute flux at least
$0.42e$, hence somewhere $|E|\ge 0.42e/A$. Assume ordinary Maxwell
stress with energy density $(|E|^2+|B|^2)/2$, all other matter
nonnegative on null contractions and a positive coupling $\kappa$.
For the six null vectors $(1,\pm e_j)$ in a local orthonormal frame
the Maxwell contractions sum to $4(|E|^2+|B|^2)$ by tracelessness.
If the [null balance premise](../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L2768)
holds on this region, at least one ray at that event must satisfy

$$
 \mathrm{Ric}(k,k) \ \ge\ \frac{2\kappa}{3}(0.42e/A)^2>0.
$$

The cosmological term drops out. [Finite algebra](Transit.lean) checks
the last inequalities. The [two flat-core models](../optical_response/null_convergence/CORE.md)
have zero Ricci tensor there. They can illustrate ambiguous volume and
accommodate the paths kinematically. **Neither can be the exact coupled
solution under these source assumptions.** An approximation with small
curvature is still possible. Its size is unknown without $e$, $A$ and
$\kappa$. A medium interpretation can change the stress assignment.

The [Einstein implication](../../../../Lean/ObserverPatchHolography/EinsteinBranch/Composition.lean#L64)
requires a common geometry, conserved stress, normalized coupling and
null balance. A positive sign alone leaves these open. The next
physical comparison is a measured response of a calibrated area or a
released probe to the very same moving source. No measurement here
fixes a gravitational constant or identifies a Standard Model species.
