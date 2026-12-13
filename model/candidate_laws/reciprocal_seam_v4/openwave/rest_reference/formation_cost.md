# A sharp strict pair has a measurable excitation above its lowest mode

[Simulated readings](formation_cost.json) · [Calculation](formation_cost.py) · [Tests](test_formation_cost.py) · [Registered contact](../../SPEC.md#the-local-comparison)

On each sharp strict A–H record, call the former double D and the former vacancy V.
Orient D → V. L is the charged lower and U the occupied neutral upper. A zero
electric change leaves LU. A nonzero change gives UL with +3 in this orientation.
The observers can ask how far their particular sharp preparation lies above the
lowest stationary mode of the **same isolated pair**, in radians per continued
visit on their matched records.

Prepare fresh copies of the recorded labels. Enrol only A–H, hold the residual
and all spectators fixed, and count visits after release. This requires
isolation and product preparation. The incoming A–H reading f is a calibration.
The internal readings f and f+3 both leave charge minus internal outflow
(−3−f,f). This argument allows a nonzero residual. Any compensating exterior
must be held in common within the comparison. We do not compare absolute
phases across exterior settings.

| Incoming f | Mode gap | LU mean above minimum | UL mean above minimum |
|---:|---:|---:|---:|
| 0 | 1.573005259 | 0.744835963 | 0.828169296 |
| −1 | 1.571041917 | 0.771632070 | 0.799409847 |

## Three terminal readings

Record the probability p₁ or p₂ of finding the lower at the opposite holder
after one or two visits. On separate copies read the odd probability O of the
calibrated full exchange after one visit. Its sign convention includes the
electric transfer. With g = π/4, d = (2f+3)/72 and w = √(g²+d²), the generator
in LU, UL order, up to a common scalar, is −gX−dZ. Write z = d for LU and
−d for UL. Squaring the centred generator gives w²I, hence

    pₙ = (g sin(nw)/w)²,    r = (1/2−O)/p₁ = z/g,
    gap = 2w,    mean above minimum = w−z = gap · (1−r/√(1+r²))/2.

Thus p₂/(4p₁) = cos²w. Both tabulated settings have w below π/2,
so twice the arccosine of the square root gives the gap. For general integer f
this gives only a folded angle. At f = 70 it gives 2.011657 against 4.271528.
With independently calibrated g and the two-mode generator, the visibility
unwraps the gap as 2g√((1−p₂/(4p₁))/p₁). For integer f, sin w cannot vanish,
since w = kπ would give rational π² from nonzero rational d. Finite precision
can still fail as p₁ shrinks. The receipt propagates an illustrative absolute
rate error of 10⁻⁷ with g fixed, using endpoint bounds padded by 10⁻¹⁰.
These are simulated probabilities and conditional tolerances.

The mirror f ↦ −3−f leaves both sharp transfers unchanged and reverses
the odd contrast. Recording the lower between visits changes p₂ to
2p₁(1−p₁), below 0.501 at both tabulated settings where free p₂ exceeds 0.997.

## Which lower bounds survive?

For integer f the native gap is at least 2√(g²+1/72²), with no upper bound.
The two sharp elevations multiply to g². Either alone can approach zero or
grow without bound as the field varies. For the two small settings even
changing the Hermitian logarithm of this two-mode visit up to a scalar cannot
reduce the quoted mean elevation. The two distinct eigenphases fix the
projectors. With upper weight a = (w−z)/(2w), the least possible elevation
over all lifts is min(2wa, (2π−2w)(1−a)). The reversed order costs over 2.2
here. Larger lifts give no upper bound. The native gap floor across arbitrary
integer fields need not hold for other logarithms.

## Level 202 comparison

Use [the six issuer classes](eligible.md) at radius 13,952, seed 2026120202,
sharp shot zero, release 20261203-electric-seams-v1, manifest SHA-256
da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07.
The [panel records](../slice202/long_13952.json) distinguish two A–B gate
settings per class. Here B is held out and f is supplied separately on A–H.
The recorded A–H change assigns 82,204 issuer records to LU and 82,388 to UL.
These counts refer to the vacant-third subset. The two-mode calculation
applies to any isolated sharp strict pair with those labels.

Weighting each of these issuers once and using a common f gives native mean
w + ρd, with ρ = 184/164592. This is at least 0.78550543 for integer f,
since √(g²+x²)−ρx increases for x ≥ 1/72. The respective means at 0 and
−1 are 0.78654921 and 0.78553649. Each prediction concerns one isolated
pair per trial. The archive supplies the launch classes. Continuing the visits
is a simulated follow-up. The readings do not give work spent on the strict
write, a sum for an interacting body, an absolute rest energy or a mass in SI.

Run from the research root. Add `--mounted` to check the mounted manifest.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.rest_reference
.venv/bin/python -B -W error -m "$m.formation_cost"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_formation_cost"
~~~
