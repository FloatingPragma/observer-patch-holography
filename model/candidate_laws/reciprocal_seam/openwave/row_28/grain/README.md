# Can a local action comparison select the area per cell?

**The measured costs determine a ratio of charge strength to layer
thickness.** In the uniform Maxwell layer defined here, doubling both
the squared charge and thickness leaves every tangential comparison
unchanged, even with an independently fixed clock. One extra normal
distance would separate them. Under the proposed coupling identification
the two certified maps predict different times for that comparison.

[Calculation](read.py) · [Predictions](record.json) · [Checks](test_grain.py)
· [Scalar proof](Grain.lean) · [Turn measurements](../action_area/turn/README.md)

## Which normalization the observers have

Use ℏ = c = 1. T is light distance per local comparison. On the
[Level 202 aperture](../action_area/turn/record.json) the owners
1597150344 and 1597150392 share a seam. On matched copies one colour
charge moves before or after a free field step. The sum of the two
reverse phase costs on a single leg is D = 1/54. At each of ten
owners the measured turn costs the sum of the two legs. On two
unit faces a separate far-side response of magnitude 2/9 divided
by the cost 1/27 gives M = 6. These are commissioned simulations
at the recorded ports, with both survey hashes in the receipt.

Grant the [uniform through-field conditions](../action_area/turn/README.md#two-owners-suffice-when-the-through-fields-are-uniform),
including the source and boundary moments and exhaustion of the
leg cost. The integrated Gram diagonal for the three unit moves
is 1/(2√3). Thus the electric coefficient is u = √3 D = √3/54.
If two equal-area faces each have area 2A and exhaust their magnetic
cost with uniform density, the [magnetic comparison](../action_area/README.md#from-the-same-actions-to-a-proper-area-bound)
also gives

    H = A/T²,     M = 1/(2uH),     H = 3√3/2.

Here A is the area of one owner equivalent. The equality for H adds
hypotheses to the lower bound in the turn test. The proposed normal
comparison below requires only the electric result for u.

## An exact freedom after quantization

Consider a uniform layer of normal thickness L, keeping only the
tangential potential independent of depth. Remove normal polarization,
normal excitations and external boundary terms. Normalize the connection
so moving one charge third gives the unit Wilson phase. Let g² be its
squared coupling in rationalized units. A Maxwell kinetic term
−F²/(4g²) integrated across depth gives −LF²/(4g²) on the layer.
For a fixed integrated charge and current the same potential couples
to the full current. In temporal gauge the canonical electric
displacement per unit length is the tangential electric field times
L/g². The two Hamiltonian coefficients on canonical displacement
and magnetic density are therefore g²/L and L/g², with the usual
factor 1/2. The time-integrated electric coefficient is

    u = T g²/L.

Keep T, the in-plane geometry and the full tangential discretization
fixed. For any s > 0 replace (g²,L) by (s g²,s L). The entire
reduced action agrees, including the coupling to integer charges.
Conversely, equality of u at fixed T permits only this simultaneous
rescaling of those two positive parameters. [Lean](Grain.lean)
checks both statements at the scalar level.

In particular the canonical displacement, Gauss constraint, Wilson
phases and symplectic form all agree. The [c2–c5 shears, quantization
and ground reference](../../../SPEC.md#declared-construction) are
unchanged in the same sector. On the same prepared tangential stocks
each booked exchange translates by the same integer, with the same
amplitude. Thus each conditional reading on a given history has the
same law, and induction gives the same probabilities for any finite
adaptive sequence of these operations. This includes separate clock,
charge and number readings whose calibrations depend only on that
reduced instrument. Adding more such packets cannot separate L from
g². Changing only g² doubles the electric cost and halves the magnetic
one for a doubling of g².

This is a freedom of physical interpretations of a specified reduced
instrument. It does not assert a slab inside the hardware or prove
the existence of a three-dimensional Maxwell extension. A transverse
response, a mass calibrated by independent particle physics, or
virtual corrections depending separately on L violate the reduced
hypotheses. Changing the physical charge unit while retaining the
same integer transfers would also be detectable by an independently
calibrated external probe.

## A separating observation

Suppose there is an independent prompt normal light round trip r = 2L/T
across precisely this layer. Assume the electromagnetic unit is e/3,
so 9g² = 4πα. Identifying this coupling with the Thomson endpoint
requires the [same-scheme transport](../../../../../../code/P_derivation/README.md)
or a calibration at that endpoint. Then u r = 2g² and the
[proposed grain equation](../../../../../../paper/tex_fragments/CLOSURE_PRINCIPLE.tex)
gives, with φ the golden ratio,

    α = 9u r/(8π),      P = φ + 9u r/(8√π).

No absolute length unit enters. This is conditional on the two physical
identifications. The observed turn does not select one of the
[certified forward maps](../../../../../../code/P_derivation/runtime/selection_accounting.json).
Both support the same u by changing L/T. The last column also assumes
the planar owner area is the physical pixel, so T/ℓ_P = √(P/H).

| Declared map | P | Round trip in local steps | T in Planck times |
|---|---:|---:|---:|
| Structured running | 1.63097209586 | 0.63551570664 | 0.79231398599 |
| With gauge width | 1.63096824140 | 0.63532637706 | 0.79231304975 |

The replay propagates both root enclosures with rational arithmetic,
bounding π by the alternating series for 16 atan(1/5) − 4 atan(1/239).
The receipt encloses the unrounded values in units of 10⁻¹⁴.

For a single integer elapsed count, imagine a calibrated path taking n
identical round trips with no waiting, and a stationary proper clock
whose initial fractional phase is unknown. The count is floor(nr+phase),
so either adjacent integer can occur. The first n for which the possible
counts are disjoint is **5,350**. The first map requires 3,400 or 3,401,
the second 3,398 or 3,399. The tests check every smaller positive n.
No calibrated normal path has been identified here. A gain or delay
error would require widening the intervals before using this test.

## Independent comparison with ordinary matter

Even if the planar layer has no accessible normal mode, the ordinary
coupling could fix P under the common-area assumption. For an independently
weighed change of complete stationary mass ΔE, let Δμ be its change
of gravitational length. If Δμ = G_N ΔE with the same ordinary
G_N = ℓ_P², then two dimensionless readings suffice,

    P = H (ΔE T)/(Δμ/T).

The [three-clock proposal](../source_clocks/README.md#how-to-obtain-an-absolute-answer)
can infer Δμ/T geometrically with matched mass settings. It has no
such qualified settings on the tested aperture. The [ordinary-area
comparison](../ordinary_area/README.md) requires a volume reading
and compatible slopes. Another route would measure the requisite
shared edge density independently on the same cut. The paper's
[area-to-entropy conversion](../../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L4874-L4888)
cannot select P when both the area and entropy density carry the same
supplied factor P.

At fixed T and H the rescaling above keeps A unchanged. Its ambiguity
concerns inferring α from the action. Imposing the grain equation
and identifying A with Pℓ_P² adds a restriction. In particular, if
one comparison is assigned exactly one proper Planck time, the strong
planar hypotheses give P = H, incompatible with either displayed
root. The [common metric attachment](../../../../../../Lean/Screen/SeamCurrentPhysicalMetricAttachment.lean)
and identification of the surface as an observer's horizon remain
separate inputs.

From the repository root run

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_28.grain
d=model/candidate_laws/reciprocal_seam/openwave/row_28/grain
python3 -B -m "$m.read" | diff - "$d/record.json"
python3 -B -m pytest -q -p no:cacheprovider "$d"
(cd Lean && lake env lean -j 1 -DwarningAsError=true "../$d/Grain.lean")
~~~
