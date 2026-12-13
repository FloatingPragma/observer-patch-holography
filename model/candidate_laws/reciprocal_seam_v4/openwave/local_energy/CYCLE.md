# Could the energy come back after both contacts?

[Comparison design](PLAN.md#check-the-whole-alternation) · [Contact readings](contact.json) · [Cycle record](cycle.json) · [Exact ranks](cycle.py) · [Independent checks](test_cycle.py)

**For two specific ways of alternating 10–11 and 10–13, even measuring only at the return to the original pair leaves no nonconstant conserved energy in the class below.** This includes a control with an exact energy whenever the pair stays fixed. The test matters for a binding claim because a local interaction can change partners before the same observer checks the energy again.

## One direct reading

Use one lower and two vacancies with the relative minus sign between the lower at 10 and at 11. This is the erased control, with the same incident field as in the [contact experiment](CONTACT.md). For each contact apply the rotation, freely advance the field and undo the rotation. Let A mean 10–11 and B mean 10–13. At the start and after two contacts, on separate copies, apply the A rotation and read the free quadratic by the same three electric acquisitions. The extra rotation is part of the specified measurement. Subtract the common parked reference. The test compares ensemble means.

| Two contacts | Initial A price | Final A price | Difference |
|---|---:|---:|---:|
| A then A | .04166667 | .04166667 | 0 |
| A then B | .04166667 | .05542589 | +.01375922 |

The first two changes of price in [the switch record](contact.json) add to the second difference. The final measurement prices the result with A again, which includes the B to A switch. Each individual contact conserves its own price. This is a simulated distinction, with the comparator supplied. If the error of each A mean is below .00687 the sign of the second difference is resolved. These model units have no conversion to rest masses here.

## Scope of the stronger statement

Use all three addresses, the same two identical vacancies, fixed central field data and the regular transverse field representation of the [single-contact analysis](INVARIANT.md#operation-and-scope). A candidate energy is a tempered Hermitian form with kernel supported on equal translated electric coordinates. Require equality of the mean at the two ends of each complete A then B period on **all** Schwartz inputs. The hypothesis places no restriction on intermediate energies. By polarization it gives a form identity. No arbitrary switching order or ability to select the word inside a cycle is needed.

The two proposals tested are a separate exchange pulse at a common fraction p of each electric step and the rotation control above. The pulse result holds for every real p. It does not extend automatically to the [joint exponential](JOINT.md), which evolves the exchange and the electric term together. Energy readings translating the electric variable, conservation only on a smaller family of preparations and separately measured work remain open. The result makes no assertion about primary repair, equal charges or true bridges.

## Factor the two visits

Let i = 0, 1, 2 denote the lower at 10, 11, 13. Use physical electric offsets uᵢ equal to 0, 3e_A, 3e_B, respectively, as vectors in the electric sector with zero flux increment. In transverse formulas project out the fixed central components. Let R_A and R_B be the [π/4 rotations](contact.py) on words (0,1) and (0,2). Let F be the diagonal matrix of free branches Fᵢ at the chosen comparison point. On the common field variables branch i acts by

    T = T_p = L_p G L_(1−p),      dᵢ = (T−I)uᵢ,
    ξ ↦ T ξ + dᵢ.

Common displacements can be absorbed into the common free operator. The [shear derivation](INVARIANT.md#why-the-field-reading-must-also-be-constant) gives these differences. Write the period U = O₂ F M F O₀.

| Proposal | Choice of phase in the period | O₂ | M | O₀ |
|---|---|---|---|---|
| Separate pulses | Conjugate by D_p so the first pulse acts first | I | R_B | R_A |
| Rotate and undo | p = 0 | R_B† | R_B R_A† | R_A |

The conjugation in the first line preserves diagonal kernel support in both directions. In the chosen frame let H be the proposed energy, H′ = O₂† H O₂ and H″ = O₀ H O₀†. They obey

    H′ F M F = F M F H″,        H″ = N H′ N†,     N = O₀ O₂.             (1)

## A finite set of frequencies

A displacement W(v) shifts the canonical electric and momentum coordinates by v. Its scalar phase will not matter. Write each Fᵢ as W(dᵢ) times the same free operator, up to a scalar. This follows directly by translating before and after the two shears. Consequently F M F = V S, where S implements the common two-step linear map T² up to a common displacement. V is a unitary matrix of finite sums of displacements dᵢ + T dⱼ. The identity S H″ S† = V† H′ V implies that the kernel on the left is supported on a finite list Δ of electric differences, from pairs of these displacements.

Here is why this reduces (1) to finite algebra. In the kernel of H″ use the midpoint x of the two electric arguments and their difference u. Fourier transform x with dual variable s. The support lies at u = 0. In normalized canonical coordinates the commutator with the electric part of S† ξ S acts as multiplication by A u + B s in these variables, where (A,B) is the electric block row of T². Indeed the coordinate commutator multiplies by u and the conjugate momentum commutator differentiates the midpoint as −i ∂ₓ. Constant offsets drop out.

Apply a sufficiently high power of the polynomial ∏_{δ∈Δ} ‖v−δ‖² in the electric commutators to S H″ S†. It annihilates the kernel by the [finite jet argument](INVARIANT.md#why-invariance-forces-a-polynomial). Conjugating back gives the additional support condition A u + B s ∈ Δ. On each singular pair with r² = λ, B is r(2−λ) times the nonzero momentum normalization, since T has trace 2−λ and upper right entry r. The [chart bound](invariant.json) gives 0 < λ ≤ 4/3 on all 26 pairs. Hence B is invertible for every p.

The transformed kernel thus lives on finitely many points (0,s). The same finite jet argument at each point gives only delta derivatives. Transforming back, each contribution is a polynomial differential operator times a plane wave with displacement v_s = (0,s). This holds also for H′ by (1). More generally, polynomial differential operators times distinct displacements are linearly independent after gathering equal displacements, because their transformed kernels have disjoint point supports.

## Which word entries can accompany each frequency?

In the i,j entry of (1), move the common free S to the far right. A nonzero H′ contribution in entry i,k with frequency s must have a match on the right, for some j,l and frequency t,

    v_s + d_k + T d_j = d_i + T d_l + T² v_t.                           (2)

At the endpoint placements individual terms can cancel. To justify the existence of a match, group a row of H′ F first by the displacement v_s + d_k. In a group every k has at most one s, so a nonzero entry gives a nonzero row of polynomial coefficients. The invertible matrix M preserves a nonzero row in at least one column j. Appending Fⱼ preserves distinct groups in that column. The mirrored argument groups columns of F H″ before left multiplication by M. Thus each nonzero entry on either side occurs in some match. This argument does not require the same j to work for every entry.

Let Π read the electric part and K = h² C A⁻¹ Cᵀ. For d = (T−I)u with u purely electric, the [axis identities](test_cycle.py) give

    Π T⁻² d = [(1+p)K − p K²]u,        Π T⁻¹ d = p K u,
    Π d     = −(1−p)K u,               Π T d   = [−(2−p)K + (1−p)K²]u.

The four columns K e_A, K e_B, K² e_A, K² e_B are independent. The [minor](cycle.json) on 0–3, 1–25, 4–7 and 9–37 is 2/27589005. For a unit electric impulse, K e is minus the first difference and K² e is the second difference minus twice the first. This checks the premise using electric records and a supplied free calibration.

* Apply Π T⁻² to (2). For fixed s this determines uᵢ−uₖ uniquely from the K² coefficients when p ≠ 0 and directly from the K coefficients when p = 0.
* Apply Π to (2). For fixed t this determines uₗ−uⱼ uniquely from the K² coefficients when p ≠ 1 and directly from the K coefficients when p = 1.

Every nonzero difference between the three offsets fixes an ordered pair. Thus at each frequency the word matrix of H′ is either diagonal or supported on a single off-diagonal entry. The same statement holds for H″. Yet the two matrices at any one frequency are conjugate by N. Neither R_A nor R_A R_B† sends an off-diagonal matrix unit to a diagonal or a single matrix unit. The two columns are orthogonal and at most one column has only one nonzero entry. The outer product therefore has an off-diagonal entry and at least two entries. The same argument applies to the inverse. The [exact matrix check](test_cycle.py) verifies these supports. Both readings are diagonal.

Consequently k = i and l = j in (2). Now v_s = T² v_t. The invertible electric response B forces t = s = 0. All remaining coefficients are polynomial differential operators.

## Why even the polynomial is constant

The relation H″ N = N H′ equates the two diagonal readings at every nonzero entry of N. Both N matrices have nonzero diagonals and connect 0 and 1. Hence those two words have a common polynomial P. Both diagonal entries M₀₀ and M₁₁ are nonzero. Equation (1) implies invariance of P under F₀² and F₁², and therefore under translation by (I+T)d₁. Conjugate by F₀² to get the full orbit under T².

The [single-contact certificate](INVARIANT.md#why-the-field-reading-must-also-be-constant) gives full span of d₁ under T for every p. Every eigenvalue of T on the transverse pairs has positive real part since 0 < λ ≤ 4/3. Squaring identifies no two distinct eigenvalues there, and the two-dimensional blocks are diagonalizable. By polynomial interpolation T is a polynomial in T² on this finite space. Also I+T is invertible. Thus the orbit of (I+T)d₁ under T² spans all 52 directions. At p = 0 the [independent two-step determinant](cycle.json) for consecutive pairs of differences on 0–3 is 866009 modulo 1000033.

A polynomial invariant under these translations is constant, by the same finite-difference argument as for one contact. Finally M₀₂ ≠ 0 transfers that constant to the remaining word through (1). This proves the stated restriction, sector by sector. The chart, rotations and projection identities have executable checks. The operator argument is an analytic proof, without a full formalization in Lean.

[Replay and provenance](README.md#replay). The two-contact test reuses the Level 1 release and the original field preparation. No new settlement is involved.
