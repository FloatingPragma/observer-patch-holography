# Does a whole turn in the port records measure a whole charge?

**The same observers recover seven turns on the cell and one turn
when they join the most similar port responses. Both results survive
a change to two half charges.** A separate probe of the electric link
distinguishes the two assignments. This tests which measurement gives
the integer in OW-01.

[Design and source pins](DESIGN.md) · [Input probabilities](../order_stabilizer/readings.json)
· [Decoder](measure.py) · [Faces, phases and controls](record.json)
· [Exact geometry and sign checks](test_phase.py)
· [Which turns admit fractional electric phases?](LIFTS.md)
· [Audit of the older weighting](WEIGHTING.md)

## The comparison

Use the radius-3,000 Level 202 aperture of `20261203-electric-seams-v1`,
run manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`.
Observer A (1569405423) forms a pair with B (1569405422). Both use
gateway 1, at material ports 8 and 10. B reports 4 or 5. A later
compares with vacant C (1569405421), from slot 0, port 2 to slot 1,
port 1. The archive supplies the geometry and service order. On fresh
copies the [coherent comparison](../order_stabilizer/README.md)
supplies half an exchange, two signed material turns at A and the
inverse half exchange. Free evolution is parked. A and C compare
which end is occupied. These are calculated return probabilities.
The archive contains no such coherent scan. A port turn mixing charged
levels is an externally driven analyzer. This test supplies no closed
charge budget for that drive.

Retain both coin alternatives for each report by B. Repeat on a copy
with a preliminary positive turn at port 2. The four panels each give
576 probabilities. The phase decoder takes those probabilities with
their port and sign labels. It sees no electric readings.

## Recovering the sign

Let Qᵢ be the rank-one weak projector of port i, θ = π/6 and
Uᵢ(s) = I + (exp(−isθ) − 1)Qᵢ for s = ±1. For the normalized input
x on one panel, write Mᵢⱼ = ⟨Qᵢx,Qⱼx⟩. The return probability is
Rᵢⱼ(s,t) = (1 + Re ⟨Uᵢ(s)x,Uⱼ(t)x⟩)/2. Expanding the product gives

    Re Mᵢⱼ = Σₛ,ₜ st (2Rᵢⱼ(s,t) − 1)
    Im Mᵢⱼ = [Rᵢⱼ(+,−) − Rᵢⱼ(−,+)] / (1 − √3/2).

The first factor is 4 sin² θ = 1. In the difference the two linear
terms cancel, leaving −Im[(exp(iθ) − 1)²] = 1 − √3/2 as the gain.
With dᵢ = Mᵢᵢ, rank one implies

    tr(QᵢQⱼ) = |Mᵢⱼ|²/(dᵢdⱼ)
    tr(QᵢQⱼQₖ) = Mᵢⱼ Mⱼₖ Mₖᵢ/(dᵢdⱼdₖ).

Indeed, each Qᵢx is a scalar multiple of the port's unit vector.
Those scalars cancel around the triangle. Every dᵢ exceeds 0.0625.
Copying which route was taken makes every return ½, giving zero dᵢ.
The decoder then refuses the comparison.

Use the principal argument of each triple as its face angle. Each edge
appears in opposite directions in the two adjacent faces. The two
edge factors are complex conjugates, so the product over faces is
positive real. The sum of angles divided by 2π is therefore an integer.
Reversing the orientation reverses its sign. This finite construction
uses only the indicated triangles and the principal branch. A smooth
extension between ports would require an interpolation rule.

## Why the two sums differ

Start with the [thirty cell edges](../../../../../executable_model/carrier.py#L22-L28).
Separately join ports whose measured tr(QᵢQⱼ) exceeds ½. They are
exactly the pairs at distance two in that cell. Propagate the listed
orientation of the first triangle across each surface.

| Pairs used | First triangle | Angle on each of 20 faces | Sum in turns |
| --- | --- | ---: | ---: |
| Cell edges | 0 → 5 → 1 | 7π/10 | 7 |
| Nearest weak responses | 0 → 2 → 8 | π/10 | 1 |

For the independent check use the [two oriented frames](../../../../../experiments/joined_seam/current_epoch.py#L33-L48)
and the [compiled turns](../../../coupled/make_tables.py#L17-L32).
The cell frame uses the golden ratio and the weak frame replaces √5
by −√5 before normalizing. With wᵢ the weak unit vectors,
Qᵢ = (I + wᵢ·σ)/2. Along every edge of the chosen surface the dot
product h is constant. It is −1/√5 for the first and +1/√5 for the
second. Direct determinants in the weak frame have positive sign on
all forty oriented triples. The Pauli product gives

    4 tr(QᵢQⱼQₖ) = 1 + 3h + i √(1 − 3h² + 2h³).

For h = s/√5 the cosine of twice the argument is (1 + s√5)/4.
The sign of 1 + 3h selects the quadrant, giving the angles above.
The tests verify the dot products and determinant identities exactly.
The replay checks the complex matrix entries against direct products
within 10⁻¹⁰ and the triangles within 10⁻⁹. An absolute probability
error ε changes each M entry by at most 17ε. The selected edge moduli
exceed 0.03, so at the file rounding error 5 × 10⁻¹² each face angle
changes by less than 10⁻⁸ radians, far from its branch cut.

## What changes when the charge changes?

Keep the double at −3 raw units. Use the corresponding change at birth
and opposite electric shifts on the exchange and its return. These are
comparison writes in the coherent calculation. The [deployed input
check](../catalogue_echo/PRODUCER.md) selects the first row. A separate
link arm uses the earlier calibration of one radian per raw unit, with
the material turns idle and no preliminary tilt.

| Outward shifts at A for products 4 and 5 | Changed material probabilities out of 2,304 | Link return given B reports 4 | Given B reports 5 |
| --- | ---: | ---: | ---: |
| 0 and 3 | 0 | 0.00500375 | 1 |
| ¾ and 9/4 | 0 | 0.18591319 | 0.86584443 |
| 3/2 and 3/2 | 0 | 0.53536860 | 0.53536860 |

For every real shift f the matched return cancels f with −f. The
material arm therefore gives the formula for R above. A copied route
removes the interference. With the link exposed, its own return is
(1 + cos f)/2. B's report selects the complementary product at A.
The link distinguishes these controls, with other angles subject to
the usual phase ambiguity.

For an electric inference one could independently establish that the
product carrying share a has face phase exp(i a φ) for every measured
principal angle φ, with one consistently oriented electric phase per
edge. Multiplication over faces would force 7a integral on the cell
and a integral on the second surface. The first condition alone allows
a = 1/7. This premise concerns the relation between two instruments.
Neither the port algebra nor consistent rotations identify their
phases. The [gauge paper](../../../../../../paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.tex#L1309-L1319)
and [finite seam classification](../../../../../../Lean/Screen/SeamU1HolonomyClassification.lean#L45-L66)
leave the physical connection open. Changing the electric assignment
here leaves every material turn unchanged. The result supplies no
independent selection of a whole electric charge.

From the RER root, using the project Python environment, run

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_01.port_phase
python -B -m "$m.measure"
python -B -m pytest --import-mode=importlib -q model/candidate_laws/reciprocal_seam/openwave/row_01/port_phase
~~~

Pass `--manifest PATH` to the first command to recheck the mounted
radius-3,000 run manifest. The default uses the pinned returns and
release manifest in the repository.
