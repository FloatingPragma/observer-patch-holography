# Does changing the field generator preserve Q's zero total slope?

**2a · No.** The [centred generator](q_action.md) gives zero change of
total field action across the Q launches. The principal oscillator
generator with unchanged longitudinal price gives a slope between
**.00158863784 and .00158867154**. The first electric answers on AB
and CD already force the positive sign. These are two predictions for a
calibrated energy comparison. The integer-stop histories are the same.

[Exact bounds](q_generator.json) · [Calculation](q_generator.py) ·
[Independent spectral check](test_q_generator.py) · [Q trial](q_release.md)

## Two choices of energy

Use the same Level 202 r3000 follow-up with a sharp closure, held charges
and zero initial magnetic flux. Count free field writes from the handoff.
Use the [local action calibration](q_action.md) χ = 1/108. Put
D = h² Cᵀ A⁻¹ C with h = 1/3, C the oriented face-by-seam incidence
and A the diagonal face weights. The free step has

    E₁ = (I−D)E₀,       Eₙ₊₁ = (2I−D)Eₙ − Eₙ₋₁.

A face has at most 6A boundary edges. Each edge separates at most two
faces. Bounding a difference square by twice the two squares in the
dual form h² A⁻¹ᐟ² CCᵀ A⁻¹ᐟ² gives 0 ≤ D ≤ 4I/3 on any such completion.

On an oscillating mode of eigenvalue x write cos ω = 1−x/2, 0 < ω < π.
For its two-component step T the real principal logarithm is
ω(T−T⁻¹)/(2 sin ω), by the two eigenvalues. The [conserved quadratic](rail_work.md)
generates (T−T⁻¹)/2. Thus on the zero-magnetic launch the two action readings are

    H* = χ E₀ᵀ E₀,           Hlog = χ E₀ᵀ f(D) E₀,
    f(x) = ω/sin ω = ∫₀¹ dt / [1−x t(1−t)].

Integrate after centring t at ½. Use f(0) = 1, retaining the specified
electric price on the static sector. This is the principal logarithm
of the **linear field map on each oscillator**. It makes no choice
of a principal many-particle eigenphase. Additive common backgrounds
cancel. A charge-dependent static offset, an extra winding on a mode
or a different unit changes the comparison. See also the
[earlier oscillator gaps](../local_energy/SCALE.md).

## A first-write test

Order the words AD, AC, BD, BC. Their probabilities are
((1−p)/2,p/2,p/2,(1−p)/2), where p is Q's nonzero rate. Their [first AB
and CD reports](q_profile.json), in thirds multiplied by 9, are
(−14,13), (−12,−17), (16,11), (18,−19). Let a and b be the corresponding
oriented unit seam vectors and u± = a ± b. The two high words have
electric launch vectors e ± 2u₊. The two quiet words give e ± 2u₋ with
the same e. Taking differences BD−AC and BC−AD and dividing by four
therefore measures (I−D)u± on AB and CD.

The readings give u₊ᵀDu₊ = 4/9, u₋ᵀDu₋ = 2/9. All four H* equal 16χ.
The slope for Hlog is 4χ times the difference of the two u± quadratic
forms of f(D). The integral gives D/6 ≤ f(D)−I ≤ D/4 since
x t(1−t) ≤ 1/3. The two identity terms cancel. Hence

    1/1458 ≤ d⟨Hlog⟩/dp ≤ 2/729.

Absolute error ε on each first electric reading costs at most ε on
each D form with exact launch values. The lower bound remains positive
for ε < 2/45.

## Four writes and a held comparison

On separate matched copies collect the signed electric profiles at
stops 0 through 4. Both faces of every nonzero input link are included
at each step. The [receipt](q_generator.json) saves their pairwise
inner products, counting each seam once. The recurrence gives Dʲ E₀
for j ≤ 4 as linear combinations. Pairing them gives all moments
E₀ᵀDᵏE₀ through k = 8. Expand the integral for f. The coefficient of xᵏ
is (k!)²/(2k+1)! and the remaining tail is at most half the eighth
term by the same bound 1/3. This yields the stated interval on the
exact simulated readings without assigning unmeasured exterior modes.
The truncated chart diagonalization is only a numerical control.

For the two settings p = 3/4 and 1/4, a meter of total free energy in
the common action units should report a difference of zero or about
.00079433. Errors below .00019 per mean separate the two predictions
with the stated exact inputs. Such an independent meter, including
the longitudinal price and subtraction of the common background,
has yet to be established.

**2b · Consequence for the [radius test](q_radius.md).** The principal
choice changes the total, so no scalar rescaling of the measured
redistribution gives it. For any finite signed spatial profile μ with
that positive total on an unbounded flat slice, take radii in the
same cN units as the radius test. The ball prediction
π∫(R−r²/R)₊ dμ is continuous from zero. Divided by R it tends to
π μ(total) by dominated convergence. Some fitted R therefore always
gives ln 2. An independent region, stress assignment and proper clock
are still needed. The total alone gives no local profile.

Run `python -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.q_generator`
from the repository root.
