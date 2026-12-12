# Where did the electric signal reach the receiver?

Keeping both contacts at [one of the pulse receivers](../../vacuum/ray/README.md) brings the source decision forward one count. A single marker hit is ambiguous.

The [map comparison](../turn/README.md) predicts the seven unused bins from the signed changes on the three links and two proposed sky drawings.

**Five local occupation readings pick out the two contacts with opposite
electric changes.** The first recorded change at Near is negative on
the direction labelled 3 by the [colour comparison](../README.md).
At Far, direction 3 carries a positive change. The receiver recovers
the absolute changes 1/27 and 1/243 without the gate labels or the
pulse strengths in the inverse. Summing over the twelve ports would
erase both signed signals.

[Plan](DESIGN.md) · [Level 202 contacts](stations.json) · [Predictions](record.json) · [Replay](read.py) · [Independent checks](test_marker.py)

## What was observed and what was simulated?

Use [formation 30004791520251](https://ldc.floatingpragma.ai/catalogue.html?run=level202-r3000&id=30004791520251)
on the radius-3000 survey of release `20261203-electric-seams-v1`.
The [catalogue pulse](../../../../../../particles/observer_census/free_modes/photon/README.md)
starts with a change of −3 charge thirds on seam 71 from 1597173417
to 1597173422. In shot 0 two pairs record their signed outward changes
on the [closed aperture](../../../../../row_02/field_mass/manifest.json).
Their [deposited readings](../../../../../row_02/field_mass/ticks.ndjson)
and the run, aperture and port evidence have digests in the receipt.

Read each listener at the first change of the deposited contact on
its own record. The other two changes at that owner come from replaying
the 27-face field recurrence. The links start at zero here. Simulate a
separate probe on copies of these sharp readings. The new apparatus,
repeats, contact selection and ensuing material detections are supplied.
The occupation counts below are model probabilities.

| Observer | First count | Positive peer and port | Negative peer and port | Magnitude in charge thirds |
|---|---:|---|---|---:|
| Near 1597173408 | 2 | 1597173456 at 1 | 1597173411 at 3 | 1/27 |
| Far 1597173328 | 3 | 1597173456 at 3 | 1597173664 at 10 | 1/243 |

The third link has zero change. In the local frame of the sign
detectors the unit directions for 1, 3 and 10 are approximately
(0.526,−0.851,0), (0,0.526,−0.851) and (−0.851,0,0.526).
Orientation here refers to a **marked contact of that receiver**.
These are two separate local frames.

## How the electric change makes a mark

1. On each copy choose one of the three enrolled gateways uniformly.
   Hide that choice from the decoder. Supply one colour of charge +1
   at the receiving end and one neutral weak upper at its peer. The
   other eleven local material ports are vacant. Balance the extra +1
   on a spare path away from the peer. Two +1 stocks followed by a −3
   stock take outward link additions 1, 2, 3 starting from the receiver.
   These adjustments leave the tested link unchanged. Park the other
   contacts and the face evolution during detection.
2. Apply the [electric half exchange](../../../../../../electric.py)
   (I+iS)/√2. At the two stock orders the outward field is F and F−1.
   Book one electric factor of [c4](../../../../../../SPEC.md#declared-construction).
   The phase difference in the exponent of exp(−iδ) is
   δ = ((F−1)²−F²)/108. Apply a receiver phase θ on the neutral stock
   and undo the half exchange. The neutral arrival probability is
   (1−cos(θ−δ))/2. This uses the same full material and link exchange
   twice. On either final order both alternatives have the same flux.
3. Use θ = 0, π/2, π, 3π/2 on separate copies. The colour along
   (1,φ,0) stays fixed on a paired pulse of ports 1 and 2. The neutral
   upper gets the phase. The replay verifies this with the exact
   generators. No phase depends on the selected link or its field.
4. Resolve whether the neutral arrived. On arrival expose all thirty
   internal material bonds equally for 7π/6, then read its position.
   Include misses in every denominator. The same
   [neutral exchange generator](../../../../../row_21/signal_order/SIGNAL_CONE.md)
   preserves electric readings throughout the internal motion.
   For adjacency A the generator is (5I−A)/2 plus the scalar contrast
   5 × 8. Let T be the squared moduli of its propagator.

At each detector bin k subtract the corresponding blank probability
at F = 0. Write p₀ through p₃ for the four differences. The signed
reading is

    sₖ = Im{ exp(i/108) [p₂−p₀ + i(p₁−p₃)] }
       = Σₘ Tₖₘ sin(Fₘ/54)/3.

The sum runs over the three physical contacts. The signal arises
from work on the exchange and internal motion. No decision compares
a field with a threshold or chooses a target direction.

## Predicting the occupation from observer 0's sign records

Use the 01 branch of the [independent angular readings](../record.json)
at observer 0. Divide each signed sum by its branch weight. Let D be
the dot table and J the permutation taking each ray to the opposite
one. Round to the four exact classes ±1 and ±1/√5. On the cell,
the five neighbours have dot product +1/√5. The adjacency therefore
satisfies A = (11ᵀ−I−J + √5(D−I+J))/2, where 1 is the all-ones vector.
The row sums of D vanish, JD = −D and D² = 4D. Thus the following
projectors and frequencies follow from the signs.

| Projector | Frequency |
|---|---:|
| 11ᵀ/12 | 0 |
| D/4 | (5−√5)/2 |
| (I+J)/2 − 11ᵀ/12 | 3 |
| (I−J)/2 − D/4 | (5+√5)/2 |

Sum each projector times its phase and square the entry magnitudes.
This predicts T without loading the gateway labels or the material
bonds. The detector uses the bonds directly. Both instruments use
the same local port names, as declared in the construction.

Assume a single ordered pair of equal and opposite changes +f and
−f, with 0 < f < 27π. Test all 132 ordered pairs of distinct ports,
without the list of three actual gateways. The signed pattern for
pair a,b is (T[:,a]−T[:,b]) sin(f/54)/3. Use bins 0,1,4,5,8. Divide
each candidate and the observations by their largest absolute entry.
The minimum maximum-entry separation of candidates exceeds 0.205.
The winning pattern gives the two labels. Its unnormalized peak fixes
f by arcsine. All seven unused bins agree with the prediction, including
the zeroes. The two archived traces give the strength check.

Five is minimal for **this signed comparison over all 132 possibilities**.
Each entry of T depends only on one of four dot classes. For each of
the 495 sets of four bins the [tests](test_marker.py) find two pairs
whose class indicator differences agree on every selected bin.
Those collisions persist for any exposure. Knowing the three available
ports or retaining other detector readings changes the problem.

## Resolution and limits

The smallest peak in the five used bins on these two examples exceeds
3.6 × 10⁻⁶. An absolute error ε below 1.7 × 10⁻⁷ in each signed reading
moves the normalized pattern by at most 2ε/(peak−ε), below half the
separation. This is a required precision on combinations of probabilities.
For a known pair with unit coefficient peak m, an interval for f follows
by applying 54 asin(3x/m) to the observed peak plus and minus ε on the
admitted branch. The shot counts needed to realize that precision were
not tested.

* Removing the source transfer as in the matched opening 43, omitting
  the work phase or copying the intermediate path gives zero signed signal
  at both appointments. The aperture can respond later on opening 43.
* Using the weak angular table in place of the colour signs misses
  both normalized patterns by at least 0.259 even after trying every
  pair. Changing the material generator could change that comparison.
* A distributed preparation can give the same electric increments as
  the catalogue event. A probe presented with the same sharp inputs
  returns the same answer. The test localizes where the reading occurred.
  It cannot identify a unique distant origin.

The marked comparison assumes the native correspondence between material
and angular port names. A simultaneous change of all labels carries
every prediction along with it. Independent registration of remote
frames, the physical bearing of an incoming ray, the area of its light
front and a conversion of counts to elapsed time remain open.

Run from the research root. Append `--mounted` and the release observations
directory to the reader to verify both enrolled triples and the full
deposited trace against the mounted survey.

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_28.record_ball.recovery.ports.marker
python3 -B -m "$m.read"
python3 -B -m pytest -q -o consider_namespace_packages=true model/candidate_laws/reciprocal_seam/openwave/row_28/record_ball/recovery/ports/marker
~~~
