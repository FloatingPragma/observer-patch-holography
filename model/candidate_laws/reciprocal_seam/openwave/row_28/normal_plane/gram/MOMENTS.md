# Where the three-survey discrepancy comes from

**Three successive increments detect three additional independent responses.** Observer 0's returns cannot be the complete free-fall separations of the [two-survey experiment](README.md) in any fixed positive metric. Every smaller matched selection also fails as a closed tidal subsystem. The exclusion tolerates ±0.00025 per raw normalized return under reciprocity.

[Exact inequalities](moments.json) · [Reader](moments.py) · [Independent incidence check](test_moments.py)

## What the short records establish

Call the signed return matrices at four comparisons Y₀ through Y₃. Reverse the common sign of the increments for convenience. Form

    A = Y₀−Y₁,    B = Y₁−Y₂,    C = Y₂−Y₃,
    J = [[A, B], [B, A+C]],    R = A+C − B A⁻¹ B.

The leading principal minors certify the positive definite inequalities

    A > I/2,   B−A > I/2,   2A−B > I/2,   J > 0.007 I.

For an error e per raw entry the operator norm changes by at most 18e in the small matrices and 24e in J. This follows from the maximum entry times the dimension. At e = 1/4000 all four remain positive definite, as does the Schur complement R of A in J. Applying any full-column-rank matrix of mixtures at **both** source and receiver preserves strict positivity by congruence.

Normalize A to I by congruence, writing the new B and C as b and c. All eigenvalues of b are strictly between 1 and 2. The measured matrices satisfy

    c = b² − I + A⁻¹ᐟ² R A⁻¹ᐟ²,    det c > det(b²−I) > 0.

Conjugate the positive increment by the inverse square root of b²−I to see the strict increase in determinant. The [held volume bound](README.md#testing-the-level-202-signals) for any fixed positive receiver metric requires the reverse inequality. Its triangular proof works in every dimension by the same elimination. For the three launches the ratios are 0.279686 and 0.257839. No value of Λ enters this comparison.

## The source of the excess

Let F be oriented link by face incidence, K the diagonal matrix of measured coefficients and X the three launch columns in link coordinates. Put Q = F K Fᵀ, U = K¹ᐟ² Fᵀ X, L = 2I − K¹ᐟ² Fᵀ F K¹ᐟ² and V = L U. The resting preparation has x₋₁ = x₀ = X. The free field gives xₜ₊₁ = (2I−Q)xₜ − xₜ₋₁. Matched receivers read Yₜ = Xᵀxₜ. Substitution gives

    A = UᵀU,   B = UᵀV,   C = VᵀV − UᵀU,
    J = [U V]ᵀ[U V],   R = Vᵀ(I − U(UᵀU)⁻¹Uᵀ)V.

J therefore tests the dimension reached by one further operation. Its rank is six. The three new responses have independent components outside the initial span. This is an observable consequence of propagation into the surrounding loops. The independent check uses incidences and corner counts to construct U and V without using the measured Y matrices.

## A general limit on this experiment

On any complete registered chart with the specified free step, the number of seams on face i is at most its corner count nᵢ. Sum squared differences across links and use (a−b)² ≤ 2(a²+b²). For every vector v,

    ‖F K¹ᐟ² v‖² ≤ 2 Σᵢ nᵢ kᵢ vᵢ² = (4/3) ‖v‖².

Thus 2I/3 ≤ L ≤ 2I. On the range of K¹ᐟ² Fᵀ the upper bound is strict in finite dimension. For any matched launch set with A positive definite, b is the compression of L to the orthonormal columns of U A⁻¹ᐟ². The no-focus condition through 3T requires bᵀ H b > H for the transformed positive detector metric H. Test on eigenvectors of b. All its eigenvalues must exceed 1. If R is nonzero the determinant contradiction above applies even when R has only rank one.

If R vanishes, equality is necessary throughout the triangular volume bound. Any nonzero off-diagonal row in the triangular representation of H¹ᐟ² b H⁻¹ᐟ² strictly reduces one positive determinant by the Schur complement formula. Hence that representation must be diagonal. Its singular values equal the eigenvalues of b, all below 2. Each tidal eigenvalue inferred by the two-survey formula is strictly negative. In particular **a complete three-dimensional reading of this type cannot give a nonnegative vacuum trace**. A closed control with diagonal b = (5/4, 4/3, 3/2) satisfies the held equality.

This limit concerns resting launches, matched linear returns, consecutive increments at equal proper gaps and the constant tidal operator before focusing. Physical observer ranges could be a different function of the records. The argument leaves the sign of the actual vacuum curvature open.

From the repository root run

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_28.normal_plane.gram
d=model/candidate_laws/reciprocal_seam/openwave/row_28/normal_plane/gram
python3 -B -m "$m.moments" | diff - "$d/moments.json"
python3 -B -m pytest -q -p no:cacheprovider "$d/test_moments.py"
~~~
