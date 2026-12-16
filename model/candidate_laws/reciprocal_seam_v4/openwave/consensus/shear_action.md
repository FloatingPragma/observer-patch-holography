# Which coefficients of a gravity action could these observers determine?

**One second preparation separates the overall coupling from a curvature correction in a specified flat linear theory.** It requires four weighted light comparisons for a single extra power of the wave operator. In this test the guide records supply the changing stress. The light comparisons are controls on supplied metrics. There is no measured gravity coefficient.

[Guide and metric checks](shear_action.json) · [Reproduction](shear_action.py) · [Controls](test_shear_action.py) · [Finite identities in Lean](ShearAction.lean) · [First preparation](shear_source.md) · [Detector](cone_shear.md)

## 2a · A source with a varying curl

Keep the same two independent banks, fair hidden sign, 80 sweeps per delay unit, two local continuing writes per sweep and matched origins. Use 37 stops k=−18…18. Use w=k/80 and the two primitive drives w⁴/4 and w³/3. The central differences are w³+w/80² and w²+1/(3·80²). Calibrate the two gains on sign-visible releases at k=5. Erasing phase fails that calibration. For signs ε,δ=±1 and α=3/5, β=4/5 use the following weighted means of the normalized replies at indicated delays.

* Bank X uses ε times the difference between α times the first drive's reply at −εx and its reply at −εαx−δβz, divided by 3αβ².
* Bank Y uses εδ times the second drive's reply at −εαy−δβz, divided by 2αβ.

Averaging over both signs cancels the finite-step corrections. This gives f=xz²−x³/3 and g=yz. Query one argument on each bank with a fair interchange. Both signs of the shared launch are equally likely. Reverse Y alone between arms. The product expectation on the positive arm is half of K(P,Q)=f(P)g(Q)+g(P)f(Q) times the two gains. The negative arm reverses it, so the calculation doubles the positive result.

For the field interpretation use smooth coherent displacements ±√(t/2)(f+s g) on a flat patch with arm s=±1. Each wave is harmonic. In the [angular construction](../row_28/current_field.md) the drives can stay on disjoint open patches with their antipodes. For the cubic take an odd angular weight with third moment the negative coefficient tensor of f. For the quadratic take an even one with second moment the coefficient tensor of g. Such weights exist by inverting the Gram matrix of homogeneous monomials against a smooth even bump positive on a subpatch. A homogeneous polynomial zero on an open cone is identically zero. The traces vanish by harmonicity, killing the lower moments of the same parity. Hence angular averages of the shifted delay powers give the same waves over a plateau. Cut off the primitives smoothly outside. The finite angular menu alone does not supply the continuum vacuum.

The kinetic off-diagonal stress difference has components y(z²−x²) and 2xz² on xz,yz. Its curl S is x²+z². The diagonal of K is now 2fg. The scalar improvement contributes a gradient to these two components, hence zero curl. The previous rim cancellation and parity ratio do not automatically apply. The finite calculation differentiates K once in each argument by symmetric differences at spacing h, then takes a centred curl at spacing 1/16. The result is S+h²/3. Subtract the result at 2h from four times that at h and divide by three. The seven centre and axis tests recover S and give **□S=4** under the steady polynomial calibration. [Lean](ShearAction.lean) checks the identities. Arbitrary smooth continuations require their own derivative error control.

## 2b · What gravity would predict

First, the obstruction for the [constant-curl source](cone_shear.md) extends beyond the Einstein action. Consider a differentiable local finite-order covariant equation for the metric alone, symmetric in its two output indices and zero at the flat or de Sitter blank. If the observed front is unchanged, modulo coordinates the input is a conformal scalar perturbation. For fixed time derivative order, the spatial Fourier symbol on this scalar must be a linear combination of δᵢⱼ and kᵢkⱼ with scalar polynomial coefficients. Rotations fixing k force that form and locality gives polynomials. The coefficients may depend on time. In position space the off-diagonal part is a spatial Hessian, with zero curl. Blank covariance removes the coordinate change. This cannot give a multiple of the nonzero source curl. Additional preferred directions, independent fields or changes of source interpretation can invalidate this argument.

Next, suppose a separate set of light readings actually supplies L=∂x δE_yz−∂y δE_xz on the same **flat** patch, for E the Einstein tensor. Consider the linear response class

    P(□)δE + Q(□)(η□−∂∂)δR = κ δT,
    P(v)=1+b₁v+⋯+b_D vᴰ,    □=−∂m²+Δ.

R is scalar curvature. For example, varying the metric terms R+b₁RᵢⱼRⁱʲ+cR² about flat space gives D=1 and Q=b₁+2c. This follows by integrating twice by parts in the quadratic terms and using ∂ⁱδRᵢⱼ=∂ⱼδR/2. The source curl test gives P(□)L=κS. Q drops out completely. The [free scalar action](../row_28/current_field.md) by itself selects no P or κ.

For one smooth compact axisymmetric weight ψ inside the wave region with ∫ψ=1, let C=∫ψ S. The [same four directed bearings](cone_shear.md) can supply Aⱼ=∫(□ʲψ)L for j=0…2D+1. Use the unnormalized integral even for a zero-mean weight. The derivatives act entirely on the known windows, up to order 4D+5. Use smooth compact support in an annulus. The earlier cubed window lacks the needed regularity here.

For D=1 the conditions are

    A₀+b₁A₁=κ C,      A₁+b₁A₂=4κ,      A₂+b₁A₃=0.

If A₃≠0 the last equation gives b₁. If A₃=0 then A₂=0, A₁=4κ and b₁=C/4−A₀/A₁ for nonzero coupling. The [finite proof](ShearAction.lean) covers both cases. No assumption excludes homogeneous waves.

For any fixed D≥1 the same conclusion holds. Let T shift the moment index by one and V=(C,4,0,…). Then P(T)A=κV at indices 0 through D+1. Suppose a second choice P′,κ′ fits the same moments. Apply the rival polynomial to each equation. Commutation gives κP′(T)V=κ′P(T)V at indices 0 and 1. Index 1 forces κ=κ′. Index 0 then forces b₁=b′₁ if κ≠0. The other coefficients need not agree. For example, the particular response L=κ(S−4b₁) works for every choice of higher powers because □²S=0.

**Why one fewer moment can fail.** For unknown coupling take two normalized degree D polynomials with distinct first coefficients b,c and 2D distinct small negative roots between them. Start with particular responses of couplings C+4b and C+4c respectively. The difference of their first 2D+1 moment vectors is orthogonal to the coefficient vector of the product polynomial. The Vandermonde columns (1,r,…,r²ᴰ) for its roots span this hyperplane. Add the corresponding homogeneous modes to the two responses, with signs chosen to cancel the difference. Each column is realized by a multiple of cos(√(−r)x), with nonzero ψ mean for sufficiently small roots. These stationary curls can also be realized by an off-diagonal metric perturbation H_yz with −∂x³H_yz/2 equal to the requested curl. This is sharp for consecutive moments of this projection with unrestricted homogeneous data. Other components or boundary conditions can add information.

**Precision.** Suppose two exact sequences each lie within ε of the measured moments and the sums of absolute polynomial coefficients are bounded by M. Applying the commuting products to their difference costs at most e=2M²ε per index. Thus 4|κ−κ′|≤e and 4|κ| |b₁−b′₁|≤e+|C+4b₁| e/4. Uncertainty in C and the source gain is separate. Near zero coupling, or for unbounded coefficients, exact identifiability can be experimentally useless.

## Controls and standing

Choose a unit window with C=1/1024. Supply a stationary H_yz=−κ[x⁵/30+(z²−4b₁)x³/3] with symmetric partner and all other entries zero. The directional reconstruction gives L=κ(S−4b₁). The test recovers κ=3/2 and b₁=1/16, leaves b₂ arbitrary, and retains the answer for D=1 after adding a mode of eigenvalue −16. Zero change in these light readings forces κ=0 on this nonzero source, with b₁ free. These are exact tests of one gravity projection. The example need not solve every component. No coefficient estimated from a future fit would count as an independent strength prediction for OW-26. The common clock, actual geometric response and unfitted strength remain open.
