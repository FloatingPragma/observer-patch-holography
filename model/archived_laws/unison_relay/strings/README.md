# Does an observer see a vibrating string?

**The observer can read which path the transfer took.** With both
endpoints held identical, home 14 distinguished a direct exchange from
a detour in 79 of 96 trials. Summing measured single-edge responses
gave 80 of 96. A common angular frequency predicted the tested
oscillation across several path lengths. This preparation gives a
line of initial current and a spreading field response. It leaves
confinement, a physical tension and a string spectrum open.

[Plan](PLAN.md) · [Full settlement driver](runs.py) ·
[Deliveries](paths.npz) · [Receipts](receipts.json) ·
[Reader](read.py) · [Scores](read.json) · [Tests](test_paths.py)

## What would connect this to string theory or M-theory?

* [One circle and an integer route](SCALAR.md). The central electric
  response admits a dual scalar description. The measured route matters
  even when the first circle coordinates and endpoint charges agree.
  [Counting magnetic flux](FLUX.md) then tests a proposed conserved
  momentum. The principal integer changes in 88 of 127 random histories
  with at least two writes.
* [From turns to loop response](HEAT.md). On 192 unconditioned L0
  starts the opening has a circle heat kernel. The measured next
  response distinguishes the force and exchange from fresh diffusion.
* [Eight directions](TRIALITY.md). After separating the uniform and
  slow angular channels the remaining eight admit a finite spin
  symmetry. The [oscillator test](EIGHT.md) distinguishes a five
  and a three from one common vibration on the known paths.

## Which string theory prediction?

There are three useful questions for reverse engineering.

1. **Can extended gauge excitations look like strings?** In
   [Lüscher and Weisz](https://arxiv.org/abs/hep-th/0406205) the
   low-lying energies between static sources at large separation have
   an effective string expansion. [Athenodorou, Dubovsky, Luo and
   Teper](https://arxiv.org/abs/2411.03435) study closed confining tubes
   in 3+1D lattice gauge theories and distinguish transverse excitations
   and a massive mode by their spectrum. These examples suggest
   measuring a line energy and a family of oscillations with one
   independently calibrated length.
2. **Can the same observables admit a string description in another
   dimension?** [Maldacena](https://arxiv.org/abs/hep-th/9711200) and
   [Gubser, Klebanov and Polyakov](https://arxiv.org/abs/hep-th/9802109)
   give concrete settings where field-theory and gravitational or
   string calculations are related. A productive target is one
   source-to-correlator dictionary that predicts a second instrument
   without refitting. Even a linear static potential is specific to
   the confining question. [Maldacena's conformal Wilson-loop
   calculation](https://arxiv.org/pdf/hep-th/9803002#page=6) gives
   inverse-distance dependence.
3. **Does a particular critical string theory describe the records?**
   The conventional flat-space superstring has ten target spacetime
   dimensions. The bosonic theory has a different critical dimension.
   These follow from consistency requirements of the worldsheet
   theory under the corresponding assumptions
   ([Tong, §§2.4–2.5](https://damtp.cam.ac.uk/user/tong/string/string.pdf#page=55)).
   A worldsheet has one spatial and one temporal coordinate.
   A ten-dimensional target does not imply ten independently visible
   oscillations. A claim about extra dimensions needs an explicit
   effective theory, a map to what the observer measures and a
   successful discriminating prediction. Counting ports, fit
   coefficients or ambient coordinates supplies none of those tests.

This experiment addresses the first question in a narrow domain.
The other two are possible explanations to test where they predict
identified readings.

## 1 · Compare actual paths on complete spheres

On L0 prepare endpoint loads $1-s,1+s$ and a pair of held probes at
4 and 14. Ballots and sorted first offers select a path of transfers.
Initial contrasts are full turns. Every first contact executes. Each
motion is checked in the actual words. After the first write the
source endpoints are neutral in load, while the change from opening
still enters the Gauss comparison. Through write 25 there are no
further transfers. Release the two probes on 26 and run to consent.
These are prepared pulses. The endpoints are not externally maintained
heavy quarks.

In all 166 executions the pinned Collider and opposite legal order
agree. The 5,398 active writes and 3,320 receiver seals were replayed.
The 14 calibration runs share errors across the seven paths and two
orientations. The 96 hidden-route trials and 56 known-path trials
have independent inputs. The readout never takes an electric matrix
or a random seed from the simulator. The tests audit the noise after
scoring. Every home counts $\pi/(6\ln3)$ per active write. Observers
match each other's recorded contacts and meter copies after consent.

## 2a · What looks like tension?

For path current $f$ with unit transfers on $L$ edges, the opening
electric cost on the [action calibration](../../unison_loom/ACTION.md)
is $\|f\|^2/12=L/12$. This identity holds for any such prepared path.
It gives no energy per metre. Let $D$ be the contact incidence and
$C$ the signed loop incidence. The measured half-difference of the
two opposite closing readings is $e_k$. Under this central preparation
the subsequent loop kicks are in the image of $C$ and $DC=0$.
Thus $De_k=Df$ throughout the hold. The longitudinal component

$$
 e_\parallel=D^\top(DD^\top)^+Df
$$

is constant, minimizes the squared norm for fixed divergence and
depends only on the endpoints. This follows by orthogonality to
every divergence-free difference. It leaves a time-dependent
component and the ring energy outside the minimum.

| Path from 1 | Transfers | Initial electric cost | Longitudinal cost |
|---|---:|---:|---:|
| 1–2 | 1 | 0.08333 | 0.05278 |
| 1–0–6 | 2 | 0.16667 | 0.07500 |
| 1–2–3–8 | 3 | 0.25000 | 0.08889 |
| 1–0–6–16–11 | 4 | 0.33333 | 0.09444 |
| 1–0–6–16–11–12 | 5 | 0.41667 | 0.09722 |
| 1–2–3–8–17–12 | 5 | 0.41667 | 0.09722 |
| 1–5–19–9–2 | 4 | 0.33333 | 0.05278 |

A line through the first two longitudinal costs predicts 0.14167
at five contacts. Both five-contact paths instead give 0.09722.
The [grounded graph solve](test_paths.py) independently verifies
the projection. The largest paired electric prediction error is
below $1.6\times10^{-14}$. This precision requires shared errors.

The difference between the detour and direct initial currents is
exactly one oriented pentagon around corner 1. Throughout the hold
its divergence stays zero. The fraction of the squared electric
difference outside those five edges reaches 39.8% at write 2 and
99.0% at write 15. This is measured spreading of a difference.
A separate calibration would be needed to partition the energy of an
isolated closed string.

## 2b · What could 14 infer with the route hidden?

Home 14 shares no corner with 1 or 2. The detour goes through its
neighbor 19. This matters for locality. Withhold both path and
orientation. Use the same [local readings](../exchange/REMOTE_PLAN.md)
as the earlier remote test. The calibration templates are the positive
minus negative meter differences divided by two. Compare their
equal-weight sign mixtures using variance three. The path labels
enter only to check the decisions.

| Actual route | Called direct | Called detour |
|---|---:|---:|
| Direct | 41 | 4 |
| Detour | 13 | 38 |

The one-sided chance tail is $4.97\times10^{-11}$. On the separate
56 known-path runs the spreading response gains 976.24 log units
over freezing the original path and 342.50 over keeping only the
longitudinal contribution. The nonlinear model gains only 1.61
over its linearization in these independent readings.

**A simpler explanation.** Retrospectively,
[sum the signed single-edge responses](add.py) from the earlier
[bearing sweep](../exchange/BEARING_PLAN.md). No training path enters
this predictor. It gets [80 of 96](add.json) right, using the same
blind histories. Paired controls resolve departures from exact
addition up to 0.176 in an electric channel. The whole-path templates
gain only 1.00 log unit over the sum on the 56 noisy trials. The
one additional correct choice gives no reliable preference between
the two decoders.

## Do the oscillations scale with length?

[Mode reader](modes.py) · [Frequencies and scores](modes.json)

This follow-up uses 48 independent histories, eight for each shortest
route. The single-edge [angular fit](../exchange/DEPTH.md) suggests
a simple rival to a family of path-specific oscillators.
On the linearized surface, the three nonzero bands of $CC^\top$
have angular frequencies 0.61679, 0.92730 and 1.02676 radians per
active write. Every shortest route excites all three in this model.
Project the recorded electric closes onto the normalized projection
of the initial current in the lowest band and average after aligning
signs. The predicted amplitude $a$ is the norm of that projection.
At close $t+1$ for $t=0,\ldots,24$ the profile is

$$
 a F_t(\omega)=a\frac{\cos((t+1/2)\omega)}{\cos(\omega/2)}.
$$

This half-step phase follows from the kick followed by drift. The
reader verifies all three modes plus the static term against the
full linear recurrence. Compare the fixed lowest frequency with
$\omega=b/L$, $0\le b\le\pi$, keeping the same gains and launch.
This tests one proposed reading of the measured band. Contact count
is only a proxy for length.

* The fixed prediction gives a noise-weighted squared error of
  150.81 over 150 readings. A common frequency fitted on a grid
  is 0.61733. The one-edge fit alone is weak and peaks near 0.891.
* The fixed angular prediction gains at least 156.75 log units over
  this inverse-length family, allowing for the grid. The trigonometric
  expansion of $F_t$ has constant term $(-1)^t$ and cosine coefficients
  $2(-1)^{t-j}$ for $j=1,\ldots,t$. Thus $|F'_t|\le t(t+1)$.
  Multiplying each derivative bound by $a/L$ and half a grid spacing
  bounds the possible change in the residual norm. The estimate uses
  ordinary floating-point arithmetic.

The test concerns a central electric response on a finite sphere.
It neither measures a flux-tube energy gap nor excludes other
polarizations, longer strings, or a dual representation. In the
next comparison the same observer would need two independently
ranged endpoints, controlled transverse excitations, a calibrated
work measurement including the source, and a longer-distance level
spacing predicted from the short-distance calibration. The competing
surface prediction remains the control.

## Reproduce

From the repository root use the [Relay environment](../exchange/README.md#replay).

~~~sh
base=model.candidate_laws.unison_relay.strings
python -B -m "$base.runs" ../large-defect-collider
python -B -m "$base.read"
python -B -m "$base.add"
python -B -m "$base.modes"
python -B -m "$base.random_runs" ../large-defect-collider
python -B -m "$base.validation_runs" ../large-defect-collider
for task in heat scalar flux triality eight
do
    python -B -m "$base.$task"
done
python -B -c 'import json
from model.candidate_laws.unison_relay.strings import heat, validation_runs
print(json.dumps(heat.report(validation_runs), indent=1))'
python -B -m pytest -q -o consider_namespace_packages=true model/candidate_laws/unison_relay/strings
~~~
