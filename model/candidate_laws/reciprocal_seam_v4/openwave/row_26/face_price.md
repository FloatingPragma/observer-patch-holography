# Which coefficients can the home observers recover?

**Six local ratios predict two unused links and all 80 joint settings.**
At the link BK, a wrong relative sign passes every calibration on a
single link. It predicts three times the observed return when DL also
fires. This tests how the field responds to a current.

[Readings](face_price.json) · [Forward calculation and inverse](face_price.py) ·
[Controls](test_face_price.py) · [Symmetric response checks](test_face_span.py) · [Pulse energy](return_work.md)

## 2a · A comparison that cancels each local gain

Use the [settled contacts](settled_bc.md) on both matched Level 202
cuts, release `20261203-electric-seams-v1`, seed 2026120202, shot zero.
The [charge extract](settled_bc.json) gives the manifest digests.
Run the [return experiment](return_work.md) on fresh copies, with a
common launch and one intervening field write. The forward calculation
propagates the signed jump around each face on the [oriented chart](rail_flux.md).
The inverse receives only the incidence and two differences at each
chosen link. It has no area input.

The first difference j is the outward booking jump at the end of
field write one. The second, ΔE, is the returned reading minus the
matched blank at write two. For a solo launch form s = −ΔE/j.
A fixed affine display with any nonzero gain at that link gives the
same ratio. Assume the linear response has the form

    ΔE = −Cᵀ diag(w) C j,

where C is the signed face-by-link incidence. Each solo ratio adds
the two adjacent weights. The readings below use electric thirds.

| Link | Faces | j | ΔE at that link | s |
|---|---|---:|---:|---:|
| AB | 3,6 | −3 | 1/2 | 1/6 |
| BC | 6,7 | 3 | −1/2 | 1/6 |
| BK | 3,7 | 4 | −8/9 | 2/9 |
| AJ | 5,6 | 1 | −1/6 | 1/6 |
| DE | 6,8 | 4 | −2/3 | 1/6 |
| EF | 6,9 | −1 | 1/6 | 1/6 |

The triangle gives 2w₆ = s_AB + s_BC − s_BK. Each of the other
five weights is a measured sum minus w₆. The determinant has magnitude
two, so these six scalar readings determine the six diagonal weights.
They give **1/18 on face 6 and 1/9 elsewhere**. If each ratio has
absolute error at most ε, the three triangle weights have error at
most 3ε/2 and the others at most 5ε/2. With a separately supplied
step factor h = 1/3 the model relation w = h²/A gives A₆ = 2 and
the other five areas equal to one. Scaling h and A together can
preserve the ratios.

## Two held links and a sign test

The inferred sums predict s_CD = s_BC and s_DL = s_DE − s_AB + s_BK.
This gives ΔE_CD = 1/2 and ΔE_DL = −8/9, as in the independent
forward calculation. The signed formula agrees on ten contacts for
all 91 disjoint settings, including the calibration runs, blank,
zero currents and 80 joint settings. These 910 exact comparisons are
deterministic checks of the same law. Reporting them in thirds assumes
calibrated receivers. GA and EH have zero outward jump on this
preparation and cannot calibrate themselves by that jump.

BK and DL each jump by +4. At BK the normalized return is 2/9 alone,
1/9 with DL. Reversing the incidence of BK while leaving its recorded
current unchanged instead gives 1/3 with DL. The corresponding signed
returns are −8/9, −4/9 and −4/3. Reversing both the orientation and
the current would simply change convention. The joint comparison
tests a relative sign.

## How much survives without a diagonal assumption?

Allow any symmetric matrix M on these six faces, replacing diag(w).
The columns vᵢ of C at AB, BC, AJ, DE, EF form a basis for the space
of face sums with total zero. Each joins face 6 to a different face.
The measurable coefficients are Gᵢⱼ = vᵢᵀ M vⱼ. The five solo ratios
give the diagonal. Since the BK column is v₁−v₂, its solo ratio fixes
G₁₂. Nine further independent scalar comparisons determine the remaining
entries of this symmetric five-by-five matrix.

Use the same launches. For AJ read AB and BC, for DE read AB, BC
and AJ, and for EF read all four earlier contacts. At receiver i
divide the negative returned contrast from launch k by i's own solo
jump and multiply by the known charge ratio jᵢ/jₖ. This gives Gᵢₖ
even with independent display gains. These nine numbers are also
necessary for scalar linear measurements after the six calibrations.
A smaller family leaves a direction in the 15-dimensional space of
symmetric forms. Small changes along that direction preserve positivity
at this strictly positive solution.

Alternatively take all ten cross readings at the five basis launches
and reserve BK. If only total energies can be read, the [exact rank
check](test_face_span.py) gives nine disjoint pairs whose joint energies
complete the six solo readings.

This determines the [energy](return_work.md) of every pulse on the guide,
given χ. Even all ten contact readings for every launch leave exactly
the freedom M ↦ M + 1aᵀ + a1ᵀ for a six-vector a, where 1 is the
constant vector. In a basis starting with the constant direction, only
the complementary block enters G. For instance adding a positive
multiple of 11ᵀ changes M and preserves all 910 one-step returns and the corresponding pulse energies.
Later propagation can reach faces outside this set.

## One pulse across the boundary

Can the observers distinguish the remaining six coefficients? Let
e_f select face f. [P and Q](../row_27/rail_match.md) have incidences
e₃−eₒ and e₆−eₚ with distinct exterior faces o,p. Assume no mixing
between these six faces and the exterior, and no coupling between
o and p. Launch a unit pulse at P. Divide by its signed jump for
another nonzero amplitude. The first five guide contrasts with sign
reversed give aᵢ = vᵢᵀ M e₃. The Q contrast with sign reversed gives
M₆₃. Since v₁ = e₆−e₃, M₃₃ = M₆₃−a₁. Appending e₃ to the five
basis directions now determines all of M. Six independent scalars
are minimal after the 15 above.

The [two-cut extract](tap_stock.md) supplies a nonzero candidate.
At P the settled X and Y charges are 0 and −3. In a supplied follow-up,
exchange XY after the first free write and undo it after the second.
Divide the returned contrasts by −3 to compare to the unit pilot. The
archive itself has no such pair of bookings.

The [checks](test_face_span.py) reproduce the five existing reverse
pilot readings. The unit pulse predicts −2/9 at P and zero at Q. The
[sharp forward replay](test_tap_stock.py) uses XY's −3 jump. It
returns −1/3 at AB, zero at BC, AJ, DE, EF and Q, and 2/3 at P.
These are simulated contrasts in calibrated thirds. Dividing by −3
reproduces the unit prediction. The comparison at Q is an independent
forward calculation on the same field law. For a finite-tolerance
check on Q, establish the gain separately using the BC pulse with
Q₂ = −1/6. Keep the same controller waits in the blank.

Even the full set of responses among
these seven directions is insufficient with an unconstrained
exterior. Add 11ᵀ/90 on the six faces and subtract the corresponding
constant matrix on o,p. The two changes cancel on every tested
pair and the new eight-face matrix remains positive definite.

## 2b · What the word area means here

These are coefficients of a fixed **field update**. The ratios do
not by themselves give a physical area or a change of area. For
the [gravity test](../GRAVITY_PLAN.md) compare an independently
surveyed boundary at fixed reconstructed volume on the same two arms.
A theorem using stress also needs the same source calibrated as stress.
Relabelling the recovered coefficients as proper areas would supply
that missing identification by hand.

From the repository root run

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$m.face_price"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_face_price" "$m.test_face_span"
~~~
