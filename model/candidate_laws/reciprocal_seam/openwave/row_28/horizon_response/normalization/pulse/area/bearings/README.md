# Can the returned frame survey the interior shell?

[Four stops](../ruler/README.md) exclude the entropy of the first failure as the full stationary entropy in the tested comparison.

**Two returns per bearing place all twelve marks at 3/5 of the
horizon radius in one static reconstruction.** Their bearings give
twenty equal angular sectors. One sector on this supported shell
has **9/500 of the proper area of the horizon**. Measuring the proper
area of just that interior sector would give the absolute curvature.

The inference requires the [five-turn calibration](../../turn/README.md)
and the same optical transport for the new circuits. The experiment
returns colour correlations. Their physical interpretation and an
absolute area standard remain open.

[Question](DESIGN.md) · [Exchange replay](read.py) · [All returned signs](record.json)
· [Controls](test_bearings.py) · [Scalar proofs](Bearings.lean)

## A comparison at observer 0

Use the same a–b–j path, 1597151118 (observer 0), 1597151106 and
1597150785. The [port comparison](../../../../../record_ball/recovery/ports/README.md)
also uses spare 1597150787 and gives twelve calibrated unit sign
vectors n. The receipt checks the common geometry and both Level 202
manifests in release **20261203-electric-seams-v1**, including
**level202-r3000** with SHA-256
**4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47**.
These are simulated follow-ups. Keep the same pure pairs, selectable
colour frames, paired exposures, flag counts and later disclosure
used in the five-turn comparison.

For each n take separate copies for the two routes. Start balanced
and go first to the **+X or −X mark of the half exchange**. Write
e for the positive unit X axis and s for the chosen sign. Set the
second home sign to 3n/5. Return to balance. The middle and final
legs use the existing positive partner filters. The retention for
each complete circuit exceeds 6.5% of the original trials. Keep a
record of the other outcomes. The joint comparison concerns the
retained copies.

Read the whole three by three table Q of mean home and partner
sign products in the common frame, using the partner's transposed
convention. Both local sign means vanish. The vector

    T = (Q₃₂−Q₂₃, Q₁₃−Q₃₁, Q₂₁−Q₁₂)/(1+trace Q)

is the rotation axis times the signed tangent of half the return
angle. For these routes it equals

    Tₛ = −s (e × n)/(9−s e·n).

**Why the exchanges give this turn.** With σ the three sign matrices,
the positive square roots of the first and second home tables are
proportional to I + s e·σ/3 and I + n·σ/3. As in the five-turn
calculation, the right factor in the second step must be positive.
Up to normalization it is the following product with a unitary U.

    (I−s e·σ/3)(I+n·σ/3) U
      = [z I + d·σ − i w·σ] U / 9,
    z = 9−s e·n,   d = 3(n−s e),   w = s e × n.

Take U proportional to z I + i w·σ. Since d·w = 0 the product is
Hermitian. Its trace and determinant are positive. This fixes the
unitary by polar decomposition. Returning to balance leaves U,
whose conjugation on the signs gives T = −w/z. The replay checks
the unitary and the nine correlations from the exchange amplitudes.

## Recovering angles without the port input

Assume one regular centred static vacuum patch with K = Λ/3. The
five-turn implication supplies K positive, R = 1/√K and the two
opposite first stops at areal radius 3R/5. Their dimensionless
stereographic radius is 1/3. Use the **same stationary first stops**
for all twelve tests and the same second stop for the two signs of
each test. Require all three legs to be optical geodesics and the
whole returned Q to give Levi-Civita transport in the same comparison
frame at the centre. A common reversal of orientation leaves the
recovered angles intact. Separate unknown rotations between the
circuits would change the conclusion.

Let m be the unknown physical bearing of one second stop, α its angle
to the positive reference axis E and y its areal radius. Put

    b = (y/R)/(1+√(1−(y/R)²)),     0 < b < 1.

Reflection across the plane through the centre and the two stops
is an optical isometry. The plane is totally geodesic. Its unit
normal is parallel along it because the tangential covariant
derivative of that normal is the negative shape operator and the
normal component vanishes by unit length. Thus the planar return
formula of the five-turn proof applies to the three-dimensional
rotation with axis normal to this plane.

Write U and V for the inverse lengths of T₊ and T₋. Nonzero turns
exclude parallel bearings. The optical formula gives

    U b sin α = 3−b cos α,      V b sin α = 3+b cos α.
    d = (V−U)/2 = cot α,        L = (V+U)/2 = 3/(b sin α),
    b = 3√(1+d²)/L,             y/R = 2b/(1+b²).

For the calculated readings, U and V are
(9 ∓ e·n)/√(1−(e·n)²). Hence b = 1/3 and y/R = 3/5 for every
second stop. This conclusion is inferred from the turns. Setting a
colour sign to 3n/5 had no prior implication for its proper radius.

The azimuth is in the unit normal N = −T₊/|T₊|. Up to a common sign
it is E × m divided by sin α. For every pair the decoder takes

    mᵢ·mⱼ = (dᵢ dⱼ + Nᵢ·Nⱼ)/√[(1+dᵢ²)(1+dⱼ²)].

This follows by expanding the dot product of two cross products.
No supplied E, n, adjacency or distance is an input to the inversion.
The inferred Gram table equals the calibrated sign Gram table. The
twelve bearings are therefore congruent up to a common orthogonal
map. The twenty triples with positive pairwise dots give the
[one-cover colour sky](../README.md), each with solid angle π/5.
This uses the exact port calibration. The empirical count of sheets
alone would leave the angles free.

## Which area matters?

For each triple take the angular sector bounded by shorter great-circle
arcs on the **supported shell**. Its area follows from the areal
coordinate y. Direct optical chords between the three stations can
leave the shell and do not enclose this area.

    A = y² π/5 = 9πR²/125,       A/(4πR²) = 9/500,
    Λ A = 27π/125.

A survey using the optical metric of the central clock on the same
shell would give A/(1−y²/R²) = 9πR²/80. The two area standards differ.
[Lean](Bearings.lean) checks the scalar inversion and proper-area
factor. With an independently established ordinary-gravity entropy
S = A/(4ℓP²) for this sector, ΛℓP² = 27π/(500S). Neither the
frequency 1/20 of a stored face label nor an elementary address count
measures this sector's proper area.

## Falsifiers and resolution

* Keep just the first turn for port 1. A perpendicular bearing with
  the same oriented normal and b = 3|T₊| gives that identical return
  at **0.55220528 R**. Its second return would have T₋ = −T₊. The
  measured second return differs by more than 0.01 in tangent norm.
  For a separately unknown radius and bearing this is why the
  opposite stop matters.
* Rotate only port 1's two comparisons a quarter turn about X.
  All turn magnitudes and all twelve recovered radii are unchanged.
  The inferred dot product of bearings 1 and 0 moves from +0.447214
  to −0.723607. A shared axis reference matters.
* In these calculations an absolute error of 0.00001 on each joint
  correlation preserves the face list. Every tangent norm lies between
  0.05 and 0.13 and each denominator exceeds 3.9. Thus the tangent
  vector error is below 0.000011 and each inverse length error below
  0.0045. With L ≥ 9 the error in y/R is below 0.0035. Unit normals
  move by at most 0.00044. Normalizing the vector (d,N), whose length
  is at least one, gives pairwise dot errors below 0.01. The [tests](test_bearings.py)
  check these bounds. This budget presumes the exact first-stop
  calibration. It covers neither the precision of that calibration
  nor the physical assignment of the sign frames.

Run from RER.

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_28.horizon_response.normalization.pulse.area.bearings
d=$(printf %s "$m" | tr . /)
python3 -B -m "$m.read" | cmp - "$d/record.json"
python3 -B -W error -m pytest -q -o consider_namespace_packages=true -p no:cacheprovider "$d"
(cd Lean && lake env lean -j1 -DwarningAsError=true "../$d/Bearings.lean")
~~~
