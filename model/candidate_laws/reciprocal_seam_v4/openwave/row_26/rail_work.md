# Two outside readings give the work of one charged exchange

**Q can measure the change in a conserved field energy without locating all the charges.** Across 1,320 calibrated launches, two electric answers distinguish 98 values of the work. A change of circulating flux defeats this inference. Two incident face readings restore it. The same added signal occurs when the controller supplies energy and when it takes energy away.

[Local records and predictions](rail_work.json) · [Calculation](rail_work.py) · [Forward replay](test_rail_work.py) · [Lean proof](RailWork.lean) · [Circulation control](rail_flux.md)

## 2a · One launch and two independent comparisons

Use the [registered eleven homes](../ELEVEN_HOMES.md) on Level 202 r3000,
release `20261203-electric-seams-v1`, seed 2026120202, shot zero, manifest
SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`.
The contacts are archived. The [Collider comparison](https://ldc.floatingpragma.ai/LSS/data/reciprocal_seam_v4/active-charge.json)
and these readings are simulated follow-ups. Use sharp charge in thirds,
three +1, one −3, seven zeros in GABCDEHJKLF order. Route the unique
balanced electric flux on the ten tree links. Set other electric and
magnetic entries to zero.

Take one free field write. Book **one whole exchange** B→C with its
current and continue field writes without resetting. B is 1597177784,
C is 1597177736. Each counts the agreed field records from its own launch.
The booking occurs between the first and second field writes. It is
externally scheduled. Autonomous coherent motion of the charges during
these field writes is a different experiment.

* **At the booking** read BC in the B→C orientation at launch and just
  before the booking, e₀ and e₁. Write δ = q(C)−q(B). The [registered
  exchange](../../SPEC.md#the-local-comparison) increments the BC reading by δ.
  The field work is W = χδ(e₀+e₁+δ), with the declared χ = 1/108.
  Positive W means the field gains energy.
* **Outside** read Q = 1597177412→1597177456 at field writes two and
  three. In [the table](rail_work.json) multiply the eleven charges by
  the Q matrix and divide by 1458. The last two columns give 1,135
  possible pairs. Every placement in each class has the same δ and W.
  The closest pair with unequal W differs by 13/1458 in its larger
  component. Absolute errors strictly below 13/2916 per answer suffice.
  The corresponding gap for unequal δ is 27/1458. A single one of the
  first three answers fails. Even the three answers at P together leave
  22 classes with conflicting work.

The [reverse pilots](../row_27/rail_match.md) determine the matrix here.
The independent forward test propagates exact rational fields from each
of ten single-link launches. Both reproduce the Collider columns.
The decoder enumerates the allowed preparations. It uses no supplied W
as a detector setting. The local comparison can check its predictions.

| Charges in guide order | δ | 1458 Q₂ | 1458 Q₃ | 1944 W |
|---|---:|---:|---:|---:|
| −3 0 0 1 1 1 0 0 0 0 0 | 1 | 1413 | 1366 | −71 |
| 1 1 0 1 −3 0 0 0 0 0 0 | 1 | −1233 | −1320 | 73 |

## The action and why the two BC readings suffice

Let C now denote the oriented face-by-link matrix, A the diagonal face
areas, b the signed magnetic entries, y = A⁻¹ᐟ² b and K = A⁻¹ᐟ² C/3.
The prepared electric field is E. With a prescribed electric increment
jₙ before each free step, the registered equations are

    yₙ₊₁ = yₙ − K(Eₙ+jₙ)
    Eₙ₊₁ = Eₙ + jₙ + Kᵀyₙ₊₁.

For zero initial magnetic readings use auxiliary x₋₁ = 0 and x₋₂ = −E₀.
Take xₙ−xₙ₋₁ = Eₙ+jₙ. Then yₙ₊₁ = −Kxₙ. The first differences and the
curl are the readable quantities. The source action is

    S = χ Σₙ [‖xₙ−xₙ₋₁‖² − ‖Kxₙ₋₁‖² + 2 jₙ·xₙ₋₁].

Varying xₙ₋₁ at fixed endpoints gives
xₙ−2xₙ₋₁+xₙ₋₂ = −KᵀKxₙ₋₁ + jₙ. Substitution recovers the two steps.
For arbitrary initial y₀ keep the same x₋₁ and x₋₂ and replace the
potential square by ‖Kxₙ₋₁−y₀‖². The second difference gains Kᵀy₀,
and yₙ₊₁ = y₀−Kxₙ gives the same update for every initial field.
Multiplying the entire action by a positive constant leaves the
equations unchanged. The [controller comparison](../row_23/pulse_gap.md)
would test its normalization against a material measurement.

This is a discrete field Lagrangian with an imposed current. It gives
no equation for the controller and contains no spacetime metric variation.

The free step preserves

    H/χ = E·E + y·y − E·Kᵀy.

Indeed write v = y−KE and compare (E,v+KE) with (E+Kᵀv,v).
Both give E·E + v·v + E·Kᵀv. Changing only the BC entry by δ at the
second endpoint gives the formula above since (Kᵀv)ᵦ꜀ = e₁−e₀.
The electric square alone misses 732 changes. In 40 cases using the
launch square instead changes the sign classification including zero.

**What is forced.** Allow any homogeneous quadratic conserved on all
free field inputs with the same pure electric part. Write its remaining
terms as 2EᵀMy + yᵀNy with N symmetric. Comparing the same two endpoints
gives KᵀN = Kᵀ and makes (2M+Kᵀ)K skew. If a mixed term couples a link
only to incident faces, the three links AB, BC and DE meet the hypotheses
of `incident_BC` in [Lean](RailWork.lean). Their common contribution is
face 6 with the same orientation. Their other faces are 3,7,8 respectively.
Each pair of residual coefficients on face 6 must sum to zero. Thus all
three vanish. The zero diagonal then kills the remaining coefficient on
BC's face 7. The BC work is unique in this class. Independently, invariance
under staggered reversal (E,y) ↦ (E,KE−y) fixes every mixed term without
the locality condition. All-input conservation is a structural requirement
on the candidate energy, stronger than conservation on the finite table.
These arguments leave χ and the physical conversion of the unit open.

## An independent test with an unknown incident field

Keep the signed e₀. Take matched copies with and without the booking.
At J (1597177432, slot 0) and L (1597177738, slot 1) compare the
participating teams' first integrated magnetic readings, multiplied by −3, giving
F₆ and F₇. These are the same faces used by BC. The participating teams
compare the signed face records together.
For a paired second electric answer at Q,

    δ = −18(Q₂ on − Q₂ off)
    1944 W = δ(36e₀ − F₆ + 2F₇ + 18δ).

The first identity follows by propagation of the single BC increment
across face 6. The second uses its area two and the opposite face's
area one. With absolute error ε < 1/72 per Q answer, round δ to the
nearest integer. For errors η₀,η₆,η₇ in e₀,F₆,F₇, the resulting
absolute error in 1944 W is at most |δ|(36η₀+η₆+2η₇).

The [extra circulation](rail_flux.md) keeps all starting tree readings
and the first three Q answers fixed. It changes F₇ by −1 at unchanged
F₆. These two teams recover 45 versus 43 in units of 1/1944. Both
readings are needed if using only e₀, δ and these two first face records,
even within the original calibrated set. With arbitrary added
circulations, the [twelve independent changes](rail_flux.md) show
that even P and Q together through write four cannot replace a
missing face. For a [return booking](return_work.md), subtraction of a matched blank also removes the need for absolute field initialization. One calibrated reading of the weighted difference
2F₇−F₆ would also suffice.

## 2b · Does the work predict a change of propagation?

In the two displayed launches the incremental answers (on minus off)
are identical at Q, namely (0,−81,−162)/1458. This equality extends
to every subsequent linear field comparison at fixed current. The
second variation of S is independent of j and the incident field.
For any common small pilot added in both arms, subtracting its
respective blank therefore yields the same response, at any amplitude
where the sharp current is held fixed. Conversely, work 12/1944 occurs
with currents −4 and 1, producing different incremental signals.

This control separates the emitted pulse from a change in the response
to a second pulse. OW-26 needs a source that fixes the observers'
inferred acceleration and its strength. OW-27 needs a common clock
and bending response. An energy supplied by a controller does not fix
either, or the [rest ordering](../row_15/clock_split.md). A matter probe
can respond through a [different mechanism](../row_27/fork_current.md).

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -W error -m "$m.rail_work"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_rail_work"
~~~

Pass the pinned Collider `active-charge.json` as the sole argument to
`rail_work` to compare its two panels. From `Lean/` use
`lake env lean -DwarningAsError=true ../model/candidate_laws/reciprocal_seam_v4/openwave/row_26/RailWork.lean`.
