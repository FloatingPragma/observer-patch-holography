# Can a failed comparison measure a proper area?

**Three station weights could give an absolute area in Planck units. A
fourth tests that inference.** At the [half exchange](../../turn/README.md)
the first three stops would give 1.2403 nats for the entire horizon.
Including the next stop requires 12.6665 nats from the last three.
One observer recording the first failed pair cannot use those counts
as the complete stationary record on these balls. The failure holds at
every fixed nontrivial exchange angle, even with perfect calibration.

[Replay](read.py) · [Intervals](record.json) · [Algebra](Ruler.lean) ·
[Controls](test_ruler.py)

## Which comparison could fix the scale?

Grant the same centred static vacuum chart, the radial identifications
in the five turns and the [angular survey](../bearings/README.md).
Extend the very same projectivity to the fourth positive station. The
[projection check](../../turn/test_turn.py) covers every interior step.
Take the whole round ball on a static spatial slice to avoid any lateral
walls. Write R for the horizon radius and x for the areal radius in
units of R. With radial proper length element R dx/√(1−x²), one gets

    a(x) = x²,                  area = 4π R² a,
    v(x) = [asin x − x√(1−x²)]/2,  volume = 4π R³ v.

Assume each mutually exclusive word i describes the ball at its last
confirmed station. This assigns whole spherical cuts to the radial tags.
Require affine mean area and volume over these words. Require the
Shannon entropy of the tags plus the mean proper area divided by 4ℓP²
to be stationary for every two-sided transfer at fixed probability
and mean volume. This is a proposed physical identification. The
[finite record theorem](../../../../../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/TileCapacity.lean#L125)
makes its implication testable. As in the [two-collar test](../../../../../../row_26/causal_stationarity/SELECTED_REFERENCE.md),
a prepared distribution by itself supplies no stationarity principle.

Put S = πR²/ℓP². The score S aᵢ − log pᵢ must be affine in vᵢ.
On three increasing radii take t = (v₂−v₁)/(v₃−v₁). Move unit
weight to the middle from the outer two in proportions 1−t and t.
The corresponding contrast ΔF = F₂−F₁−t(F₃−F₁) gives

    S = Δ log p / Δa,      Λ ℓP² = 3π / S.

The unknown volume scale cancels. The denominator is positive since
da/dv = 2√(1−x²)/x decreases strictly. Two distinct stations leave
the volume coefficient free. Three determine a candidate S. Four
can contradict the candidate even when both answers are positive.
The [Lean file](Ruler.lean) checks the scale elimination, the entropy
spread bound below and the half-radius conversion.

## What observer 0 can record

Use release `20261203-electric-seams-v1`, level202-r3000, manifest
SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`.
The replay checks the [pulse receipt](../../record.json) and both
manifests. These are simulated follow-ups to event 30004791520251.
Use the same prepared opening at 1597151118 and 1597151106 with
probe 1597150785, parking, X frame, fresh probe colours and disclosure.
Each attempted pair consists of the two bookings h and 2π−h,
stopping on the first changed probe colour. Compare with the separate
round trips on matched copies. Write c = cos⁴(h/2) with 0 < c < 1.

* After n kept pairs the two squared amplitudes are 1/2 and cⁿ/2.
  The confirmed sign is xₙ = (1−cⁿ)/(1+cⁿ). Conditional on the
  optical hypotheses this locates the station.
* A first rejection after n kept pairs has probability
  pₙ = (1−c)cⁿ/2 per opening. Both rejection branches leave the
  same home sign −X. The tag counts previously accepted pairs.
  A further record of which visit failed adds constant conditional
  entropy since the two weights have ratio 1 to √c at every n.
* Attempt up to five pairs. Retain the centre failure and the
  surviving fraction (1+c⁵)/2 in the record. Compare only transfers
  on n = 1,2,3,4, all strictly interior and uncensored. One may check
  this necessary condition without assigning any area to the other
  outcomes. The nested surviving fractions would double count copies.

| Setting | First confirmed x | S from stops 1,2,3 | S from stops 2,3,4 |
| --- | ---: | ---: | ---: |
| h = π/2 | 3/5 | 1.2403 | 12.6665 |
| h = 2 acos(3⁻¹ᐟ⁴) | 1/2 | −0.6042 | 4.1913 |

At x = 1/2 a sector of solid angle π/5 has proper area S ℓP²/20.
This is a quarter of the corresponding outer sector. One outer face
with 4²⁰² equal subdivisions also has a quarter containing 4²⁰¹ of
them. Relating one subdivision to a measured proper area requires a
separate calibration. The second setting was chosen for this test.

The [intervals](record.json) allow simultaneous absolute errors of
0.0001 in each x and relative errors of 1% in each p. The first
setting then gives 0.89 to 1.60 versus 10.71 to 14.83. For the
second the signs remain opposite. These are resolution requirements
on inferred readings. The calculation uses ideal commands and model
probabilities. The tests also check an artificial distribution
proportional to exp(7a−5v), recover S = 7 from both triples and detect
a 10% change in the last weight before renormalization.

## Why no fixed angle repairs the discrepancy

Write u = atanh x. Then log pₙ = constant − 2uₙ. Agreement at four
distinct positive stops would give four zeros of

    2u + S a(tanh u) + B v(tanh u) + C

for some B,C. Its derivative would vanish at least three times.
With w = sinh u > 0 each such zero requires

    2(1+w²)^(3/2)/w = −2S − B w.

The second derivative of the left side is
2(2w⁴+w²+2)/(w³√(1+w²)) > 0, checked by [differentiation](test_ruler.py).
A strictly convex curve meets a line at most twice. This argument
uses interpolation of the explicit functions between four records.
It requires no continuum of physical observations.

## What a larger record would have to supply

A refinement at fixed tag, area and volume with conditional entropy
Hᵢ and unchanged conditional probabilities during the transfers adds
Hᵢ to the score. It requires

    max Hᵢ − min Hᵢ ≥ S Δa − Δ log p.

At the [nominal Level 202 scale](../../../../../mechanism_record/screen_radius.py)
S = 5 × 4²⁰² × 1.6309682414, the first triple at either setting
requires a spread above **3.35 × 10¹²¹ nats**, allowing the errors
above. This number uses the proposed scale only to quantify the gap.
Even an enormous fixed equal subdivision of every tag cancels in Δ.
If using just one twentieth of the area instead, with proportionate
volumes and no side terms, the required spread remains above
1.67 × 10¹²⁰ nats.

The open premise is a physical entropy or capacity comparison for
these same cuts at the ordinary coefficient. A different record,
different admitted variations or independent proper area survey
requires its own test. This exclusion applies to the tag entropy
and the specified cut assignment.

Run from RER.

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_28.horizon_response.normalization.pulse.area.ruler
d=$(printf %s "$m" | tr . /)
python3 -B -m "$m.read" | cmp - "$d/record.json"
python3 -B -W error -m pytest -q -o consider_namespace_packages=true -p no:cacheprovider "$d"
(cd Lean && lake env lean -j1 -DwarningAsError=true "../$d/Ruler.lean")
~~~
