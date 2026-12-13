# Can an interaction energy make the exchange pulse conserve energy?

[Question](PLAN.md) · [Exact determinants](invariant.json) · [Calculation](invariant.py) · [Independent check](test_invariant.py) · [Field conventions](../joint_field/ACTION.md)

Consider a lower and a neutral neighbour at 10 and 11. The holders compare which of them has the lower and the sign of a complete exchange, including its electric write. Observer 0 can compare the electric response on 0–3. The [three terminal acquisitions](../joint_field/ENERGY.md) also reconstruct the free quadratic on separate copies. Can one add a fixed interaction reading so that every preparation gives the same mean total just before and just after the contact?

**For a single exchange pulse placed anywhere in the electric step, every conserved reading in the class below is constant on the chosen sector.** This holds separately at each of the 101 circuit links on the enrolled Level 1 chart. It rules out preserving a nontrivial field energy by adding terms of any finite order in the face flux, even with arbitrary smooth electric coefficients of polynomial growth with their derivatives. The proof allows coefficients involving all seams at once.

The comparison requires equality for all input amplitudes in the stated domain. It does not require a single run to record incompatible quantities. For each nonconstant Hermitian expression there must be some preparation for which its mean changes. The proof supplies no universal lower bound on this change, no apparatus for arbitrary expressions and no claim that all the preparations are reachable by strict repair.

## Operation and scope

Fix one active link a, a nonzero signed charge difference J, the two orders of the labels and the exterior sources. In the [translated coordinates](../joint_field/ACTION.md#reduction-using-the-three-addresses) write

    E = y + J e_a P,      P = |1⟩⟨1|,      S = X.

Here e_a is the unit seam vector, X flips the two words and P selects the second. On 10–11 use J = 3 and word 1 places the lower at 11. The translation keeps the face flux Φ fixed. Fix the central electric coordinates of y and the central face flux. The remaining field uses the regular oscillator representation with [yᵢ,Φ_f] = iκ Cᵢf, signed face incidence C, positive diagonal areas A, κ = 18, h = 1/3 and χ = h/(2κ). The choice of central readings need not be zero.

Write the proposed product in order of action from right to left,

    D_t = exp(−it χ EᵀE),     B = exp(−iχ ΦᵀA⁻¹Φ),
    R = exp(−ig(I−X)),        U_p = B D_(1−p) R D_p.

The fraction p precedes exchange. This covers both endpoints and the midpoint. The proof works for every real p and sin(g) cos(g) ≠ 0, including g = π/4. This specific product on a circuit is a comparison proposal. The [joint electric exponential](../joint_field/ACTION.md) puts exchange and the electric term in one generator and needs its own argument. No change to the registered bridge dynamics or to the equal-charge proof follows here.

Use two-component Schwartz functions of the 26 transverse electric coordinates q. A reading is a Hermitian form with tempered distribution kernel supported on q = q′ in these translated variables. In particular a differential operator of finite order with smooth, polynomially bounded coefficients and derivatives qualifies. This restriction concerns changes of the **electric configuration**. A spatially short operation can lie outside it if it translates a circulation. The exchange X itself acts without any translation here. The proposed free quadratic χQ and g(I−S) both belong to this class. Constants can depend on the fixed central data.

## Why invariance forces a polynomial

Conjugate by D_p to start the comparison just before exchange. This multiplication preserves diagonal kernel support. The new operation is F R with F = D_p B D_(1−p), diagonal in the word index. Denote the transformed reading by H. All factors and their inverses preserve Schwartz space. Equality of the mean on every normalized input implies the form identity by scaling and polarization,

    F† H F = R H R†.

Consequently V = D_p† H D_p and W = B† V B = D_(1−p) R H R† D_(1−p)† both have diagonal kernel support.

**Finite order.** In coordinates (q,u) with u = q−q′, a tempered distribution on u = 0 has finite normal order. Indeed its bound uses finitely many weighted derivatives, say through N. A test function whose normal derivatives through N vanish at u = 0 can be multiplied by a cutoff to |u| ≤ 2ε equal to one near zero without changing the pairing. Taylor's formula makes every required weighted derivative O(ε) there, including derivatives on the cutoff. Thus only the jet through N contributes. Extending each jet coefficient with a cutoff times its Taylor monomial gives a sum of delta derivatives with tempered coefficients in q. Equivalently the form is a finite differential operator with distribution coefficients. Take N common to V and W.

Use singular axes of h C A⁻¹ᐟ² on its range. Write r for the positive diagonal singular values and z for the paired transverse components of A⁻¹ᐟ²Φ. Then [qᵢ,zⱼ] = i(κ/h) rᵢ δᵢⱼ, and B q B† = q−r z. Write ad_T V = TV−VT. For every real vector b,

    ad_(b·q)^(N+1) V = 0,
    ad_(b·(q−r z))^(N+1) V = 0.

The first identity multiplies the kernel by (b·u)^(N+1). The second is the corresponding identity for W conjugated by B. The two commutator operations commute because their generators have scalar commutator. Expanding their difference to power 2N+1 therefore gives ad_(b·r z)^(2N+1) V = 0. The z components are constant multiples of derivatives in q. All directional derivatives of order 2N+1 of each differential coefficient of V vanish. Such a distribution is a polynomial of degree at most 2N. For example, smooth it with an approximate identity, use Taylor's formula, then take the distributional limit in the finite-dimensional polynomial space.

Hence V is a matrix of polynomial differential operators. So is W, since the magnetic shear sends q and z to linear combinations of themselves.

## Why the two words must have the same reading

The diagonals of H = D_p V D_p† are polynomial differential operators. After moving all derivatives to the right, its two off-diagonals have polynomial coefficients multiplied by opposite phases

    exp(±i p χ (2J y_a + J²)).

The diagonals of R H R† = D_(1−p)† W D_(1−p) are polynomial as well. For p ≠ 0 the displayed frequencies are distinct and nonzero because the seam has nonzero transverse projection. In either diagonal of R H R† both off-diagonals of H enter with nonzero constant factors. A polynomial and two polynomials times opposite exponentials are independent, as seen by Fourier transforming the coefficients to three disjoint points. Both off-diagonals must vanish.

For p = 0 the entire H = V is polynomial. Now the off-diagonals of R H R† are polynomial and also carry the nonzero opposite phases from D₁† W D₁, so they vanish. The diagonal word structure of F and F† H F = R H R† then imply that H is diagonal too.

In either case the off-diagonal of R H R† is zero. Its factor sin(g) cos(g) forces H₀₀ = H₁₁. The common polynomial differential operator is invariant under each of the two branch evolutions F₀ and F₁ separately.

## Why the field reading must also be constant

Work in the full electric and flux coordinates for differences. Define electric and magnetic shears

    L_t(e,φ) = (e, φ−t h Cᵀe),     G(e,φ) = (e+h C A⁻¹φ, φ),
    T_p = L_p G L_(1−p),           u = (J e_a,0).

On (y,Φ), F₀ acts by T_p and F₁ by T_p followed by translation by d_p = (T_p−I)u. This follows by adding u before the complete free operation and subtracting it afterwards. Any fixed central offsets cancel between branches. Their two invariances imply invariance under the translation d_p, and by conjugation under T_pⁿ d_p. Commutator phases cancel in conjugation. A polynomial in the field variables invariant under a translation by one vector is invariant under every real multiple of it. Indeed after normal ordering each coefficient is polynomial in the translation parameter and agrees at all integers. If these vectors span the transverse phase space the polynomial is scalar.

**Endpoint rank certificate.** Use p = 0, J = 3, and let ℓ read the oriented electric component on 0–3. On a fresh copy give the selected seam the signed electric increment +3 and compensate its endpoints. Hold the sources fixed and start with zero flux difference. At each subsequent matched count compare the electric reading against the unchanged control. Differences of successive readings are

    y_n = ℓ T₀ⁿ d₀,     n = 0,…,102.

These are exact responses of the inherited free field, with one field operation per matched record supplied. No intermediate detector is inserted in the proposed contact. The first difference from 10–11 is −2/29, also obtained in the [earlier transfer test](../joint_field/LINES.md). The 52 by 52 matrix (y_(i+j)) for i,j = 0,…,51 factors into rows ℓ T₀ⁱ times columns T₀ʲ d₀. Its determinant modulo 1,000,033 is **247304** on 10–11. Each denominator is invertible modulo this prime. The rational determinant is therefore nonzero. This also proves that the receiver separates all of these directions at exact resolution.

All columns lie in range(C) × range(Cᵀ). The 27 face columns sum to zero, so the dimension is at most 52. The determinant proves equality, giving 26 coupled oscillator pairs. A different nonzero J simply rescales every column. For the other links one launch at 0–3 suffices by reciprocity. Starting at zero flux, the electric maps have initial values I and I−K and recurrence E_(n+2) = (2I−K)E_(n+1)−E_n with K = h² C A⁻¹ Cᵀ. Each is a symmetric polynomial in K. The [receipt](invariant.json) gives a nonzero determinant for **all 101 circuit links**. The four bridges have Cᵀe_a = 0 and d₀ = 0 exactly. On a bridge the field has a free invariant, and the argument correctly stops.

**All placements.** The change of starting point also changes the displacement. Since T_p = L_p T₀ L_(−p) and L_(−p)u = ((1−p)I + p T₀⁻¹)u,

    T_pⁿ d_p = L_p ((1−p)I + p T₀⁻¹) T₀ⁿ d₀.

The maximum absolute row sum of K is at most 4/3 by summing h² times the number of nonzero boundary entries divided by area over the faces touching each seam. The calculation checks this bound with fractions. On each transverse pair T₀ has determinant one and trace 2−λ with 0 < λ ≤ 4/3 an eigenvalue of K. It has no real eigenvalues there. The interpolation factor is invertible for every real p. Thus the full span holds also at the midpoint. The [independent test](test_invariant.py) builds the two half shears and the magnetic step directly and reduces the 132 by 52 midpoint orbit at 10–11 modulo 1,000,003.

## What remains open

The rank is an exact finite implication using the enrolled chart and declared field operation. It does not establish a well-conditioned reconstruction from noisy observations. The 52 directions arise by algebraic conjugation. They need no assumed sequence in which the observers can freely choose the word at every count. No separate energy balance has been proved for mixtures restricted to a particular launch, a driven apparatus or an effective long-time average. The [cycle calculation](CYCLE.md) treats a specific two-contact schedule. Kernels moving the translated electric coordinate, including functions of the complete unitary, lie outside the proof when they have off-diagonal support. No OpenWave grade follows from excluding this class.

## Replay

Level 1 release `20261203-electric-seams-v1`, seed 2026120113, mounted manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. The archive supplies the chart. The exact transfer calculations are follow-ups. Run from the repository root, omitting `--mounted` to use the deposited archive alone.

    .venv/bin/python -B -W error -m model.candidate_laws.reciprocal_seam_v4.openwave.local_energy.invariant --mounted
    .venv/bin/python -B -m pytest -q -W error -o consider_namespace_packages=true model/candidate_laws/reciprocal_seam_v4/openwave/local_energy/test_invariant.py
