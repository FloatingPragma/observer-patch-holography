# How do the counts bound the impulse response?

[Question](README.md) · [Receiver](receiver.py) ·
[Integer comparison](comparison.py) · [Checks](test_impulse.py)

## What is the pulse calibration?

Let A and L be the recovered corner areas and
difference Laplacian in the [signed survey](../bearings/VOLUME.md).
The free pulse equation for a corner mode of angle θ is

    L x / 9 = 2(1−cos θ) A x.

This follows from the two field shears. For the three
measured columns x use Σ xᵀLx / (9 Σ Aᵢ). This is C,
the sum of the three Dirichlet forms per unit area.
A constant added to any column drops out. The calculation
uses the rounded survey as the definition of the applied
settings and of the readout, including the corner averages.
The same records enter both calibrations. C is determined
without the charge data. A pulse flight speed, the energy
of a missing constant mode and a spatial distance to an
observer outside this chart are not measured by this form.

## Two ways of reading a response

Use the [transported coordinates](../joined/FIELD.md).
Write H = V + g J above the controller base. V includes
the static remainder W and full occupation price N.
The link form J sums ‖ψᵢ−Uᵢⱼψⱼ‖² once per link, with
Uᵢⱼ unitary from j to i, including field and label.
Write pᵢ = ‖ψᵢ‖², δᵢⱼ = ψᵢ−Uᵢⱼψⱼ and dᵢⱼ = Xᵢ−Xⱼ.
A position phase exp(iq·X) commutes with V. Differentiate
the mean work twice at zero. The trace is

    K = Σₐ ⟨[Xₐ,[H,Xₐ]]⟩
      = g Σ_links |dᵢⱼ|² (pᵢ+pⱼ−‖δᵢⱼ‖²).

The same expression is the derivative of the current
i[H,Xₐ] under each corresponding phase. In a matching
the odd transported outcome at i,j has probability
‖δᵢⱼ‖²/2. Score it by −2g|dᵢⱼ|², zero on other
outcomes. For the address setting score i by
g Σⱼ |dᵢⱼ|². Sum the six sample means. With setting
ranges rⱼ and n independent copies per setting,
Hoeffding bounds the two-sided tail at ε by
2 exp(−2nε²/Σ rⱼ²). Use .005 per park. This uses
ideal terminal signs as in the [separate energy reader](../joined/RECORDS.md).

For the second measurement take one axis X, one cut u
and its indicator P = 1(X > u). Let F = exp(−iH).
The difference of the two position means after
F(I−P±iP) is −4 Im ⟨Fψ,X F Pψ⟩. The two diagonal
probabilities cancel, including the term quadratic
in P. With uniform u on [−R,R], R = 38, the mean of
P is (X+R)/(2R). The constant contributes zero. Thus
the three scaled differences give

    T = −2 Im Σₐ ⟨Fψ,Xₐ F Xₐψ⟩.

This is also the sum of the derivatives of the terminal
means for small continuous phase gradients. Averaging
over whole threshold commands avoids any division by
a small gradient. The replay sorts the cut boundaries
and sums the exact interval lengths times the contrast.
A [dense test](test_impulse.py) evaluates both signs of
every cut by direct evolution, including on an input
with two distinct energies.

## Keep the one-count error

For an exact stationary input of energy E let μ be
the sum of the spectral measures of Xₐψ for H−E.
It has mass at most R². Write B = Σₐ ‖[H,Xₐ]ψ‖².
Then T = 2∫ sin x dμ, K = 2∫ x dμ and B = ∫ x² dμ.
All spectral integrals include the full oscillator
space. X preserves the domain of N and the hopping
operator is bounded.

For x ≥ 0, sin x ≥ x−x²/π. On [0,π/2] compare
cos x with its chord, integrate and reflect about π/2.
For x ≥ π use sin x ≥ −(x−π). For x < 0 use
0 ≤ sin x−x ≤ |x|³/6. With E ≤ h and V ≥ .123,

    K−2B/3 ≤ T ≤ K + R²(h−.123)³/3.

Resolve the input work to a bin of width b ≤ 10⁻⁷.
Work within each bin first and then mix. Take E at the
upper end intersected with the acceptance band, so
‖(H−E)ψ‖ ≤ b. Replacing Fψ by exp(−iE)ψ costs 2R²b
in T. Replacing twice the first moment by K costs at
most another 2R²b, from the anticommutator with Σ Xₐ².
The column of commutators has norm at most v = 3g × 5
by Cauchy over at most three incoming neighbours,
counting each departure at most three times and
checking every |d| ≤ 5. Thus the upper error in the
second moment is at most (2v+Rb)Rb. The replay adds
4R²b+(2/3)(2v+Rb)Rb on both sides.

## How to control the second moment everywhere

At i let D have the incident dᵢⱼ as columns and r be
their sum. The contribution to B divided by g² is

    ‖r ψᵢ − D δ‖² ≤ ηᵢ Σⱼ ‖δᵢⱼ‖² + τᵢ pᵢ,
    τᵢ = rᵀ(I−DDᵀ/ηᵢ)⁻¹r.

Complete the square in the incident differences.
The maximizer uses (ηᵢI−DᵀD)⁻¹ applied to −Dᵀr ψᵢ.
Each internal coordinate obeys the same bound. Choose
ηᵢ slightly above 3/2 of the largest eigenvalue of DDᵀ.
Check positivity by the three leading integer minors
and compute τᵢ by the rank-one determinant identity.
The proposed eigenvalue needs no accuracy guarantee.

For any accepted input the form H−h has nonpositive
expectation. Bound the following forms from below,

    K − 2B/3 + 50(H−h),
    K + 32(H−h),
    −K + 32(H−h).

Use the [lower envelope](../return_field/BOUNDS.md)
of W across both parks and every reference, discard
N and use the local estimates above. In the first
form the coefficient on ‖δᵢⱼ‖² becomes

    50g − g|dᵢⱼ|² − (2/3)g²(ηᵢ+ηⱼ).

For the other forms use g(32∓|dᵢⱼ|²). Round all
diagonal prices and signed coefficients down in units
of 10⁻⁶, enclosing π/4 between .78539816 and .78539817.
For a positive coefficient replace the difference
norm by |√pᵢ−√pⱼ|. For a negative coefficient use
√pᵢ+√pⱼ. The resulting scalar matrix has nonpositive
off-diagonal entries. Two coefficients in the first
full-rate comparison need the negative case.

Propose a positive column y by a shifted solve. After
rounding it to positive integers, compute each ratio
(My)ᵢ/yᵢ downward with integer products. Their minimum
bounds the form below. Subtract the ratios from the
diagonal to obtain a sum of edge squares with weights
−Mᵢⱼ yᵢ yⱼ on differences of the input divided by y.
This checks the claimed result independently of solver
precision. The [Lean identities](Impulse.lean) cover
these scalar steps. The operator comparisons above
are informal proofs.

The last form gives K − 32(H−.218) ≤ 11.383
as an operator inequality at g = π/4. Reduce that
rate by a factor s in [0,1] with all other terms fixed.
The corresponding left side becomes s times the old
one plus (1−s)32(.218−V). This cannot increase the
bound since V ≥ .123. At half rate compute all three
forms again with h = .185. The input mean then loses
half its hopping cost and half the angular allowance.
Apply the [same success inequality](../return_field/BOUNDS.md)
using .123 as a conservative floor.

## How are refusals included?

Add a separate reserve after settling the initial
flag and the energy bin. In each [total energy sector](../interchange/WORK.md)
let S ≥ 8192 be the available amount above the base.
Project the kicked input to H ≤ S before the wait and
to V ≤ S when held for the final address read. Failed
flags contribute zero. Both projections are common
to the two signs. The cut calculation therefore applies
to the same bilinear expression with the projections
inserted. The term constant in the cut still has real
expectation because the incoming vector is affordable
and the final projection commutes with X.

First omit the held projection. The missing part from
the mobile projection is an overlap between the high
components of XₐFψ and F Xₐψ. For either vector the
summed squared norms above S are at most v²/(S−h)².
Indeed on a bin [l,E] one may instead apply H−E to
these vectors, bounding the numerator by (v+Rb)².
More directly, for the entire band use the identity

    P_high Xₐ P_low =
      ∫₀^∞ exp(−tH_high) P_high [H,Xₐ] P_low exp(tH_low) dt.

Differentiate the conjugated block to verify the identity.
The column norm is at most v/(S−h). This proves the
stated v² bound without bin error. The contribution
to T is at most twice that bound.

Now restore the held projection. For either column
XₐFψ or F 1(H ≤ S) Xₐψ the H norm is at most hR+v.
Since ‖H−V‖ ≤ 6g, its V norm is at most (h+6g)R+v.
The lost overlap therefore contributes at most
2[((h+6g)R+v)/S]². The two losses sum to less than
.00119. This prices the switched operations. Preparing
the clocks, recording the flags and resetting the
apparatus remain external.

For independent signed attempts on accepted inputs the
six scaled terminal scores are bounded by R² in absolute
value. With n copies per sign and axis the two-sided
Hoeffding bound is 2 exp(−nε²/(12R⁴)). At ε = .15 a
sufficient n is 5892113217 for a 1% risk in one T.
Only the direct control probabilities and the separately
sampled sign estimates were computed. The full charged
bands use the inequalities. All results assume calibrated
phase plates, resolved cuts, the matched continuing
counts and the specified gain and controller.
