# Can a local interaction pay for the field?

**On the two tested contacts no closed update of the following class can reproduce the return rate at observer 10.** Prepare one lower with two vacancies, equally likely to start at 10, 11 or 13. Keep the same field preparation relative to each translated charge. At any matched count a conserved energy in this class forces the probability at 10 to be exactly 1/3. The [proposed joint update](../joint_field/README.md#why-the-random-start-is-useful) gives .324262 at count four. Even with the [specified tolerances](../influence/ELECTRIC.md#is-the-motion-difference-large-enough) it gives less than .33013. This difference addresses an energy question about an experimental extension. Registered v4 releases on trees with fixed exterior.

[Work question](PLAN.md#can-both-local-field-readings-account-for-the-work) · [Short calibration](patch.json) · [Exact checks](patch.py) · [Controls](test_patch.py) · [Scalar algebra](Patch.lean)

## Assumptions and result

Keep the free electric and magnetic update F and regular transverse oscillators of the [earlier calculation](../joint_field/ACTION.md). Fix all central data. Translate the charge alternatives so that the common field variables are y and Φ. On 10–11 and 10–13, E = y + 3 e_A P₁₁ + 3 e_B P₁₃, where the P's report the position of the lower. The exchange carries the specified electric write and leaves the flux coordinate fixed. Use the same translation on every visit. The initial word and the translated field are independent. A field chosen separately for each origin can defeat the comparison.

Put l = h C A⁻¹ Φ and K = h² C A⁻¹ Cᵀ. In formulas with the area matrix A, distinguish it from the contact name. Choose the active patch S to be one link or the two links. Allow the word operation to use **both** y and l on all of S. These are the electric variables and the local magnetic contributions to the next field step. Access to the two combinations per link need not give access to each separate neighbouring face. Use a fixed finite space of words. For the 1/3 comparison it consists of exactly three locations with two identical vacancies. The single-link contrast uses precisely two words. An extra prepared memory in the operation can change either prediction. For each possible visit j require

    Uⱼ = F Wⱼ,       H = χ Q(y,Φ) + h_loc,       Uⱼ† H Uⱼ = H.

Wⱼ is any unitary on the words and these local canonical pairs. The same interaction h_loc acts on this algebra alone. It can include the difference between the physical and translated field prices since Q(E)−Q(y) uses only the translated shifts and (2y−l) on S. It may include non-polynomial terms, word-dependent circulations, and operators off the diagonal of the electric representation. Require conservation on every preparation, even across a change of partners. Use smooth operators preserving Schwartz space continuously, including inverses of the unitary factors. The equalities below hold there. Equivalently one may take equality of the conserved means on this domain and polarize. A prescribed sequence of visits carries no information about the launch. The gate can act on both contacts on every visit.

The result needs an independent neighbouring field for each local pair. The [geometry test](#three-stops-check-the-geometry) below expresses this as one positive matrix. Under this hypothesis the word evolution preserves the uniform mixture at every stop on ignoring the field. There is also a single-contact consequence. For a two-word address the unconditioned response of a remote field detector can depend on the initial word through at most one binary probability, for the entire sequence. The [two contrasts at 0–3](RANK.md#the-first-two-records) violate that prediction too. No condition that any new law reproduce these particular extensions has been imposed.

For an additive price with no field-dependent correction, [one unwritten receiver](REMOTE.md) gives an independent exclusion, even without restricting the support of the operation.

## A local canonical pair and a neighbour

Write X for the matrix selecting the patch columns, initially the unit vectors of its links. Change the basis inside this same patch so that Xᵀ K X = I. This is possible by the geometry test. Work with column vectors

    x = Xᵀ y,             t = Xᵀ(y−l),         r = Xᵀ K² X,
    B = K X − X r,        b = Bᵀ y,             c = Bᵀ l.

Write d = 1/(2χ). Then [xᵢ,tⱼ] = −i d δᵢⱼ and [bᵢ,cⱼ] = i d (Bᵀ K B)ᵢⱼ since [yᵢ,lⱼ] = i d Kᵢⱼ. The second pair commutes with the first because Xᵀ K B = 0. The positive neighbour matrix makes b freely translatable without changing x or t. The free operation gives

    F† x F = (2I−r)x − t − b,          F† t F = x.

Here t is a present quadrature, available from the field at the same stop. It also equals the previous free electric reading as an operator under free propagation. No history is copied.

Write sym for half the sum of both operator orders, with vector contractions understood. The free price H₀ = χ Q(y,Φ) is, up to a term commuting with the entire local algebra,

    χ [ xᵀx + tᵀt − sym(t,(2I−r)x) + (x+t)ᵀb − xᵀc ].

For example, commuting this with x and t using i[H₀,·] gives l on the patch minus (r x + b)/2 for x, and x−(2I−r)t/2+(b−c)/2 for t. These are generator derivatives, distinct from a discrete step. Directly, split y into K X x plus a part with zero Xᵀ projection, and l into K X (x−t) plus its complementary part. In Q = yᵀy + lᵀ K⁺ l − sym(y,l) the omitted term depends only on the complementary variables. K⁺ is the inverse on the transverse range and zero on its kernel. Fixed central flux contributes a constant.

## Conservation determines the allowed gate

For one visit omit j. Since F preserves H₀, conservation reads

    F† h_loc F = W H₀ W† − H₀ + W h_loc W†.                   (1)

The left side commutes with b. Only the term −χ xᵀc on the right can give a nonzero commutator. Invertibility of Bᵀ K B forces W x W† = x. Consequently W is multiplication by a unitary matrix R(x) in the x representation, despite the initial allowance of arbitrary magnetic operations. This follows by commuting with all translations of the conjugate momentum, or from its kernel annihilated by each xᵢ−xᵢ′. The Schwartz assumptions give a smooth multiplier. Put

    Lᵢ = i d (∂ᵢ R) R†,        Pᵢ = R† Lᵢ R,        W tᵢ W† = tᵢ − Lᵢ.

The Pᵢ here are matrix coefficients, distinct from the address projectors. Translate b by an arbitrary constant in (1). On the left the first argument of the transformed interaction shifts oppositely. On the right the entire change is −χ times the shift dotted with L(x). Undo F. Subtract χ sym(x,L(t)) from h_loc. The remainder is invariant under all shifts of x at fixed t, hence a matrix function k(t). Inserting this back into (1) gives the two expressions

    h_loc = χ sym(x,L(t)) + k(t)
          = χ sym(t,P(x)) + R(x)† k(x) R(x).                  (2)

Indeed the change of H₀ divided by χ is −2 sym(t,L) + LᵀL + ((2I−r)x−b)ᵀL. The transformed first expression on the left of (1) contains −sym(t,L) and the same last term. Conjugating the difference by R† cancels the square.

Take symmetric phase-space symbols in (2). This step is exact. In each product only one factor is linear in the other quadrature. The kernel Fourier transform in the difference coordinate sends symmetric ordering with a linear factor to ordinary multiplication by that coordinate. The two resulting variables x,t vary independently. A mixed derivative ∂xᵢ∂tⱼ gives ∂ⱼ Lᵢ(t) = ∂ᵢ Pⱼ(x), necessarily constant. Therefore

    Lᵢ(x) = Bᵢ + Σⱼ Aᵢⱼ xⱼ,         Pⱼ(x) = Cⱼ + Σᵢ Aᵢⱼ xᵢ,
    k(t) = h₀ + χ Σⱼ Cⱼ tⱼ,
    R(x)† (h₀ + χ Σᵢ Cᵢ xᵢ) R(x) = h₀ + χ Σᵢ Bᵢ xᵢ.

The Bᵢ in these equations are word matrices. They are unrelated to the field matrix B above. The first derivatives and constants of (2) fix the same L,P for every visit with this H. For instance the difference in (2) for two visits first gives a difference in L of zero by varying x at fixed t, then fixes P by varying t.

## Why only classical alternatives reach the field

Differentiate Lᵢ = R Pᵢ R†. Comparing with the equality of mixed derivatives of R gives

    Aᵢⱼ − Aⱼᵢ = (i/d)[Lᵢ,Lⱼ],
    Aᵢⱼ = (i/d)[Lᵢ,Lⱼ] + R Aⱼᵢ R†.

Thus every Aᵢⱼ commutes with R(x), and by differentiation with all Lₖ. The commutator of Lᵢ,Lⱼ commutes with Lᵢ. In an eigenbasis of the Hermitian Lᵢ it has zero entries within each eigenspace, so it vanishes. Hence A is symmetric in its indices and all its entries commute with each other and with the Bᵢ. The Bᵢ commute among themselves, and integration gives

    R(x) = exp[−i(Σ xᵢ Bᵢ + Σ xᵢ xⱼ Aᵢⱼ/2)/d] R₀.

Here R₀† Bᵢ R₀ = Cᵢ and R₀ commutes with all Aᵢⱼ. Insert this expression into the last equation for k. To cancel the quadratic phase one must first show that its coefficients commute with the other terms.

In a common eigenbasis of A and B, conjugation of h₀ + χ C·x by the variable exponential multiplies each linear entry by a scalar exponential of a real linear plus quadratic polynomial. The result must still be a linear polynomial matrix after moving R₀ to the other side. If two eigenvalue lists differ, restrict to a generic line. A nonzero linear polynomial times the exponential of a nonconstant imaginary polynomial cannot equal a linear polynomial. For example compare logarithmic derivatives at infinity. All those entries must vanish. This proves that h₀ and each Cᵢ commute with all A and B. Consequently R₀ exchanges Bᵢ and Cᵢ by conjugation in both directions and fixes h₀.

Decompose the word space into joint eigenspaces of A,B,C. Every R₀ sends the block labelled (A,B,C) to the block (A,C,B), with the same dimension. The variable phase of R acts only on the field within each outgoing block. F likewise acts only on the field. Beginning with the uniform word mixture times any common field, each block carries its identity divided by the total word dimension times a normalized field distribution. This property survives every visit, even when R₀ changes. Tracing out the field therefore gives exactly the uniform mixture after every count.

For two words there are at most two occupied blocks. Even for coherent inputs, different blocks finish orthogonally and never recombine. An unconditional field reading depends only on the two initial block weights. If there is a single block the field reading is independent of the word. For any two observables or stops the determinant of two contrasts of preparations on the common field must vanish.

**If each Wⱼ in the translated frame uses only its own link**, the common L must be supported on each of the two separate link directions. Those directions are independent even after the change of basis. Their intersection is zero. Thus both gates are word-only in the translated coordinates. A physical gate addressing just one link need not satisfy this hypothesis since holding another charge in place can still change the field. This stronger statement needs one common interaction, unchanged at the switch. It does not constrain an energy balanced only after a full cycle.

## Three stops check the geometry

Use Level 1 release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. Take the [electric differences](../influence/electric.json) on A = 10–11 and B = 10–13. On fresh copies the lower leaves 10 for one count, then returns. The three owners compare the two signed differences from idle at matched counts 1, 2 and 3 from the preparation. There is one inherited free field step per count. These controlled follow-ups use the archive for contacts. They are not entries of the settlement.

Let Z be the two unscaled link columns, Gⱼ = Zᵀ Kʲ Z. Call the three matrices of observed differences divided by −3 D₁,D₂,D₃. The [free recursion](../joint_field/LINES.md#exact-test-of-visibility-and-transfer) yields

    G₁ = D₁,     G₂ = 2D₁−D₂,     G₃ = D₃+5D₁−4D₂.
    M = [[G₁, G₂], [G₂, G₃]].

M is the Gram matrix in the K form of the columns Z and K Z. Strict positivity is equivalent to independence of both the patch and the neighbours in the construction above. With the raw axes, det G₁ = 16/783 and the determinant of the neighbour Schur complement is 35201596/1251851101875. The [independent calculation](patch.py) uses exact face incidences and areas. Sylvester's criterion gives M > I/400. With errors .0002 per subtracted electric mean the maximum absolute row sum of the error after symmetrizing is at most 2(3+10) × .0002/3 < 1/400. The rank test therefore survives at this resolution with the calibration fixed.

The two-column result for each **single** link holds on all 101 nonbridge links of this chart. The four bridges have K Z = 0. There the registered two-word bridge exchange conserves its fixed generator and produces coherent transfer. Another control adds the third spoke 10–36. The three selected transverse rows then sum to zero. The extra spoke by itself supplies no further independent pair.

## Two positive controls

**An interaction confined to the two readings.** The earlier [rotate, propagate and undo](CONTACT.md#a-working-balance-on-one-fixed-contact) gives exact conservation on one link with a genuine charge signal. The remote means are reproduced by one initial rotation of a binary source. In contrast, the [rotation using the next free prediction](RANK.md#a-positive-energy-control-that-evades-the-two-count-test) uses (K y)ₐ, including the independent neighbouring coordinate b. It is outside this patch algebra. Unchanged signal speed by itself is a weaker constraint than the algebra used here.

**A wider interaction that actually transfers work at a switch.** The following deliberate alternative tests the boundary of the result. It adds no oscillator. It grants the contact access to the entire lowest transverse mode on this same chart. Choose its sign by a positive component at A, and let a annihilate one quantum in it. The [conserved free quadratic](../influence/README.md#what-the-phase-measures) prices one quantum at ν = sin θ = .35788940 in phase units, with θ = .36600659. Substituting the canonical oscillator into χQ gives ν(a†a+1/2). Supply the centre with a matched excitation gap ν, and let the two tips have equal reference price. This gap was chosen for the control.

For j = 11,13 use the visit and energy

    Wⱼ = exp[−i g (|j⟩⟨10| a† + |10⟩⟨j| a)],    g = π/4,
    Uⱼ = F Wⱼ,      H = χ Q(y,Φ) + ν |10⟩⟨10|.

Each material hop includes the Gauss translation on the physical electric records. The added displacement is transverse. The centre projector plus the mode number commutes with every visit, including a change of tip. This is exact on every number sector. The interaction generator is a direct sum of two-dimensional rotations and dark words. A source action for the control uses the [ordered amplitude action](../joint_field/ACTION.md) for that first generator and the inherited free steps in the translated frame. The generator of an individual pulse differs from the conserved price.

Take a new preparation with the transverse oscillators in their minimum input about zero and the fixed longitudinal field balancing the charges, in translated coordinates. Prepare each address with probability one third. This choice isolates the exchange of a single quantum. The field preparation differs from the original trial. The patch theorem would predict one third on **either** common translated input. On fresh copies read the address or [compare the three electric mean squares](../influence/ELECTRIC.md#how-to-test-the-preparation) to recover the occupation. Initial and final field prices below exclude the constant terms.

| Count | Visit | Return to 10 | Matter price | Mode price |
|---:|---|---:|---:|---:|
| 0 | preparation | .333333 | .119296 | 0 |
| 1 | 10–11 | .166667 | .059648 | .059648 |
| 2 | 10–13 | .083333 | .029824 | .089472 |
| 3 | 10–11 | .037339 | .013363 | .105933 |
| 4 | 10–13 | .099839 | .035731 | .083565 |

The uniform test now departs sharply from one third while the two prices sum to ν/3. To see what this costs, switch to the two launches (|10⟩ ± i|11⟩)/√2 at the same field setting. At the first count holders 6 and 20 compare the signed means on 6–20. If f is the mode coefficient there, their plus-minus difference is −2 f sin(g) cos θ = **−.0223182**. The free one-step impulse from A is exactly zero on this link. The new action grants access to a spatially extended mode, and has no demonstrated realization in one local count. A test of one quantum already suffices. No fitted rest gap, instantaneous extended coupling or extra work register is proposed for v4.

For a single rotating exchange of this form, the extended support is necessary. Replace a† by Σ fₖ aₖ† and the gap by Δ. Commuting the first generator with the stated number price requires (sin θₖ−Δ) fₖ = 0 for every k. The [distinct angles](../joint_field/LINES.md) on this chart all lie below π/2. Thus a nonzero linear creation term selects just one normal mode. The [single-link determinant](INVARIANT.md#why-the-field-reading-must-also-be-constant) at every circuit link shows that each such mode has nonzero electric support at every one of those 101 links. The resonant bridge exchange sign gap 2g = π/2 exceeds all these single-quantum prices. The control grants a different gap by construction.

## Decision and replay

The restricted class cannot both conserve one price throughout the visits and reproduce the two response signatures. It admits nontrivial conservative responses. A different patch, a different free propagation, a common balance only at the end of a cycle, an independently changing apparatus or an initially correlated input needs its own test. Neither a distribution of physical work in the registered release nor a need to replace that release follows. The same charge translation and earlier gauge test are left intact. The wider control has no gauge or particle identification claim.

From RER with the mounted source run

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.local_energy
.venv/bin/python -B -W error -m "$m.patch" --mounted
.venv/bin/python -B -m pytest -q -p no:cacheprovider -W error -o consider_namespace_packages=true --pyargs "$m.test_patch"
(cd Lean && lake env lean ../model/candidate_laws/reciprocal_seam_v4/openwave/local_energy/Patch.lean)
~~~

The proof of the operator restriction is analytic. Lean checks scalar identities for the reduction, moments and contrasts. The tests independently project the field, check the coefficient signs, compare block propagation with and without a hidden input and simulate the wider interaction in a number basis.
