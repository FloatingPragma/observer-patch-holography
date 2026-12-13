# A source-derived action for the six launch amplitudes

**The first five sweeps require at least 36 dimensions in any autonomous unitary model of the six complex return signals.** A calculation using only six amplitudes is possible if it retains the effect of earlier visits. Simply discarding all departures after each sweep changes the proportion that return. A six-component action with memory follows from the registered exchanges.

This is a finite reduction for the [signed ten on twelve holders](escape.md). It predicts comparison probabilities on that apparatus. Its frequency is a phase per sweep of four aligned local counts. It supplies no global time, universal field density, absolute energy or spacetime volume action.

[Return and fragment blocks](escape.json) · [Analysis](memory.py) · [Predictions](memory.json) · [Independent algebra and controls](test_memory.py) · [Separate test needing no reference arm](spread.md)

## Compare amplitudes at the holders

Keep the same path, preparation and release as in [the separation experiment](escape.md#one-launch-and-one-release). The receipt pins the input file and the manifest for Level 202, radius 7,904. Write V for the six orthogonal launches, F for the 16 successful fragment patterns with both colour determinants, and U for one ordered sweep. Use the phase convention in the receipt. The relevant blocks are

    Aₙ = V† Uⁿ V,       Bₙ = F† Uⁿ V,       A₀ = I,   B₀ = 0.

On fresh copies interfere the release from column j with a calibrated arm ending in column i. The plus frequencies with two quarter-turn settings are (1 + Re Aₙᵢⱼ)/2 and (1 + Im Aₙᵢⱼ)/2 after reference calibration. Thus five delays need 360 binary means. The additional absolute phase convention is arbitrary up to the same shift per sweep throughout. For B choose the appropriate fragment at the end of the reference arm. Counts include all failures. Do not test for a return at intermediate times.

One possible reference is the fragment word UCLCC, two vacancies, UCLCC with a colour determinant on each side. Keep only contact 5–6 active, the same zero exterior, and the electric price on every cut. Its phase is exp(−4in/9) after n sweeps' worth of counts by the minimum-price argument. Supply coherent routing, an end rotation from that word into the desired comparison column including its electric writes, and phase correction in this convention. No arm record can survive. Parking an arbitrary source superposition with exchanges disabled would still leave different electric prices on its components. This reference, its clock alignment and the controlled rotations are extra apparatus. A common price for the conserved stock cancels. The release on the active arm is unchanged.

For example choose the N left launch. At sweep two the probability of returning anywhere in the six-dimensional span is .000179759. Applying A₁ twice, discarding every departure, gives .000828006. At sweep five the two predictions are .000035488 and .0000000206. A terminal projection alone can separate these predictions. A reader of charge alone need not implement that projection.

## Derivation from the service

With the exterior fixed, each contact set M uses the [source Lagrangian](../../research/observer_clock/ACTION.md#1-the-coherent-action-from-the-material-service)

    L_M = (i/2)(ψ†ψ̇ − ψ̇†ψ) − Σ ‖Eₑψ‖²/108 − (π/8) Σ_active ‖(I−Sₑ)ψ‖².

The interpolation from 0 to 1 evaluates a single exponential. The electric readings E are in thirds. S exchanges the stock including its write. Varying the conjugate amplitude gives H_M = Σ Eₑ²/108 + (π/4)Σ_active(I−Sₑ). Compose the four exponentials in their measured order to obtain U. No transfer probability sets a coefficient.

Put P = VV† and Q = I−P. Insert P+Q in the product and group terms by the last source visit before the terminal one. For j ≥ 1 define

    Kⱼ = V† U (Q U)ʲ⁻¹ V,      Lⱼ = F† U (Q U)ʲ⁻¹ V.
    Aₙ = Σⱼ₌₁…ₙ Kⱼ Aₙ₋ⱼ,      Bₙ = Σⱼ₌₁…ₙ Lⱼ Aₙ₋ⱼ.

Here Lⱼ is an exit amplitude, distinct from the interpolation Lagrangian. These are identities of coherent sums. Actually recording which intermediate visit occurred would destroy terms in the comparison. The [calculation](escape.py) recovers the first five coefficients recursively from the blocks. At the first accessible exit B₃ = L₃ has full column rank. In particular a model with one repeatable linear update on the six retained amplitudes and initial data V would have to use A₁, which fails the two-sweep test.

### Varying only the six components

A specific real quadratic action follows without choosing a logarithm of the sweep. For a Fourier component with time dependence exp(−inω) set z = exp(iω). Choose the Cayley transform

    D(z) = 2i (I−zU)(I+zU)⁻¹.

On a line with U multiplier exp(−iθ) its value is 2 tan((ω−θ)/2). This is Hermitian on the regular part of the unit circle, vanishes at the required frequency and has unit slope there. Use the integral of ψ†Dψ against dω/(2π), or the corresponding sum on periodic data. Varying ψ† gives the sweep equation wherever this chart is defined. Other off-shell actions are possible. Antipodal poles require a different chart or direct use of U.

Write ψ = Vx + y with Qy = y. Solve QDψ = 0 for y and substitute. On the invertible domain the Schur complement gives

    A(z) = V†(I−zU)⁻¹V = (I−K(z))⁻¹,
    K(z) = z U_PP + z² U_PQ (I−z U_QQ)⁻¹ U_QP,
    V† D⁻¹ V = (2 A(z)−I)/(2i),
    D_eff = [V† D⁻¹ V]⁻¹ = 2i (I−K(z))(I+K(z))⁻¹.

Use V as the frame of the P blocks. The effective action is the integral of x†D_eff x with the same measure. For |z| < 1 the first two identities generate exactly the causal return and memory coefficients above. Continue the rational expressions to the circle on their regular domain. At zeros use the Schur complement directly when QDQ is invertible. At singular hidden modes retain the full equations. This reduction concerns visible responses from the specified source with no independent hidden launch. It does not reconstruct arbitrary modes orthogonal to that source.

## How much motion is missing from six amplitudes?

Form the 36 × 36 Gram matrix G of V, UV, …, U⁵V. Its i,j block is Aⱼ₋ᵢ for j ≥ i, with adjoints below. The predicted extreme eigenvalues are .661849 and 1.332991. The verifier rounds each real and imaginary part to 10⁻¹⁰. It tests G−.660 I and 1.335 I−G by subtracting .001 I, constructing a square-root factor and checking the residual Frobenius norm below .001 with integers. At most 30 complex entries per row are uncertain. With total error ε ≤ 10⁻⁵ on each calibrated binary mean including rounding, the norm error is at most 30 × 2√2 ε < .001. Thus

    .659 I < G < 1.336 I.

Any single repeatable unitary description of those complex signals therefore needs at least 36 dimensions. This dimension counts linear directions. It gives no number of constituents. Even the delayed exit alone gives 24. If a sum of UʲVxⱼ over j = 0…3 vanishes, apply F†. Only the last term can contribute, and B₃ has no kernel. Repeat with F†U and higher powers to eliminate the others. A monochromatic six-column control instead has Gram rank six and fails the certificate.

For any normalized launch x and any trial phase θ, the squared norm of Σₜ₌₀…₅ exp(itθ) UᵗVx is below 6 × 1.336. An exact line at θ contributes 36 times its weight, including all degeneracies. Its weight is below .222667. For offsets up to .1 radian, centre the six exponents at t = 2.5 and use cos u ≥ 1−u²/2. Their real sum is at least 5.9125, so the entire band has weight below .23. For offsets up to .5 use the degree-six cosine lower bound at .25, .75 and 1.25 twice each. The resulting limit is .494. The [binary return test](spread.md) tightens this last bound. These limits apply before selecting a momentum. One stable body prepared at many momenta could still give many frequencies.

## Predict a new count before extending the fit

Six delays do not determine all later phases. Factor G into 36 columns, map the first 30 to the last 30 by shifting one block and extend this isometry on the remaining six directions. Choose opposite signs on the extension, aligning the remaining component of the first column at sweep five with the remaining initial direction. Both completed models reproduce the first five complex return blocks. On the first N launch column at count 24, the two predicted real plus frequencies are .984279 and .014827. Direct propagation of the registered law gives **.501351**. The rivals are mathematical models of the return data alone. They were not required to match the fragment readings or the local exchanges.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_13
.venv/bin/python -B -W error -m "$m.memory"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_memory"
~~~

Add `--mounted` to check the manifest. Regenerate or verify `escape.json` first. The tests also vary the hidden amplitudes directly on both unitary completions, check the same first five kernels and shift the clock reference.
