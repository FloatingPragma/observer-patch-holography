# Which charged line survives a change of detector?

**Three delay comparisons at observer 1950 determine all the lines in one charged return.** The four preparations have different lowest lines. Each line is visible with either one or two return ports. The resonances inferred by eliminating the other placements change when a port is removed. Even allowing additional unseen modes, very little weight can hide near the separately measured holding gap under the precision assumptions below.

[Terminal rates](join_lines.json) · [One-port experiment](join_lines.py) · [Root enclosures and controls](test_join_lines.py) · [Two-port apparatus](join_memory.md)

## 2a · Keep one pair of bookings

Use the [same Level 4 source, five changing holders and two extra visits to the join](join_memory.md). Release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. These are simulated follow-ups. Route the first changes to 1949 and 1938, and reverse those same bookings at the detector. When the second lower crosses, the remaining left lower is at 1941, position j=2. Use that single port on input and output. Observers count sweeps of two continuing writes each. A sweep visits 1949–1951 and then 1941–1949. The middle flight is uninterrupted.

Keep all eight pulse settings x, scoring the terminal lower at 1950 with packed spectator labels on every attempt. Divide the x⁻³ weighted mean by its zero-delay value and then by ρ²ⁿ at delay n, using the [one-count parked comparison](join_memory.md#1--match-the-single-transfer-motion). This cancels the fixed gain and subtracts the common price 1/6 per count. The harmonic selects exactly the double transfer interfering with the unchanged packed alternative. The corrected record is the diagonal return μₙ of port 2 under the same unitary sweep U repeated n times. Consequently μₙ is the nth moment of a positive unit-mass distribution on the unit circle. This interpretation requires coherent bookings, exact charge tags, stable timing, identical sweeps and no extra delay-dependent gain.

| f | First angle | Second | Third | First port weight | Nearest first-return denominator angle, one port | Two ports |
|---:|---:|---:|---:|---:|---:|---:|
| −1 | .07028392 | 1.01805656 | 2.33102995 | .41729 | .53133 | 1.14521 |
| −2 | .10951750 | 1.02344324 | 2.39752080 | .43539 | .57588 | 1.13767 |
| 0 | .02853378 | 1.01267709 | 2.26704846 | .39896 | .48263 | 1.15269 |
| −3 | .14633121 | 1.02883824 | 2.46642321 | .45315 | .61653 | 1.13011 |

Angles are in radians per sweep with propagation factor exp(−iθ). **Add 1/3** to the first three columns for prices relative to packed, before the parked subtraction. These are phases modulo 2π on the specified sweep. The claim of a lowest positive line uses the displayed branch. The weights refer to the distribution seen by this single port.

## Why three delays suffice, and when two suffice

Take μ₀=1 and form the Gram matrices Tₖ with entries μⱼ₋ᵢ for i,j=0…k using conjugates for negative indices. If T₂ is positive definite and T₃ is singular, a unique monic cubic p has zero mean squared modulus. Its lower coefficients solve the leading three rows of T₃ with cubic coefficient one. The measure must live on its roots. T₂ requires at least three points, so each root occurs with positive weight determined by μ₀,μ₁,μ₂. This argument needs no bound on the ambient dimension.

Here T₂ has least eigenvalue above .072. For exact records the three possible positions make T₃ singular. Indeed the first two sweeps from j=2 reach j=1 then j=0 with nonzero amplitudes, making the first three successive vectors independent. The rounded data give the table. The resulting three roots and weights forecast **23 and 31 sweeps** within 10⁻⁹ on the rounded complex readings, also with the following control.

Apply a sign to a lower at each of 1941, 1949 and 1950 before every sweep. These supplied local pulses leave packed unchanged and flip just j=0 in the selected double-transfer block. Port 2 cannot reach j=0 in one sweep. Thus μ₁ and μ₂ are unchanged. At delay three the difference has magnitude twice the product of the three nonzero amplitudes for 2→1→0→2. All four magnitudes lie between .496 and .500. This proves minimality among consecutive delays starting at zero for this single-port harmonic with unknown interior phases. It concerns the extracted harmonic, with no requirement that the unused harmonics agree.

With **both** ports, let A=R₁ and F=R₂−A². Write the full unitary in visible and hidden blocks A,B,C,D. Then F=BC and the squared Frobenius norms of B and C both equal l=2−‖A‖²_F. If ‖F‖_F=l>0, equality forces B and C to be rank one with the same hidden direction. Indeed ‖BC‖_F ≤ ‖B‖_op ‖C‖_F, and likewise reversing the two norms. Equality also aligns the singular vectors. Let K be the visible space plus this direction. For x orthogonal to K, Bx=0 and the off-diagonal unitarity equation gives C†Dx=−A†Bx=0. Thus U maps the orthogonal complement into itself. U† maps K into itself, hence onto K by finite dimension. Therefore UK=K. Writing B=b, C=c† there, the hidden stay amplitude is

    λ = −tr(A†F)/l.

This follows from A†b=−cλ. Thus delays one and two already determine the two-port first-return rule. Saturation here follows from the one hidden placement and is checked within 10⁻⁹. The sign control leaves A alone and reverses F.

## 1 · A check from the charged dynamics

For a direct check of the three unpulsed angles use the corrected [three-price formula](join_memory.md#1--match-the-single-transfer-motion). With s=(9+6f)/108 and δ=1/6, each of the two contacts has diagonal price (δ,−s,0) plus g(I−swap) with g=π/4. Let T=tr U and τ=π+2(δ−s), the sum of the two generator traces. Then det U=exp(−iτ). The characteristic polynomial at exp(−iθ), after removal of a nonzero phase and factor, vanishes exactly when

    Im(T exp(i(τ−θ)/2)) − sin((τ−3θ)/2) = 0.

The [interval check](test_join_lines.py) computes T from the two contact diagonals since the distinct off-diagonal moves cannot return in a single sweep. It proves opposite signs 10⁻⁸ on either side of each printed angle. Three disjoint brackets exhaust the cubic. All three lines carry port weight above .17.

In contrast a first-return denominator depends on the port. For one port put G(z)=Σ wᵢ/(1−zyᵢ), with roots yᵢ=exp(−iθᵢ) and measured weights wᵢ. The first-return function (1−1/G)/z has poles at the zeros of G. Their reciprocals are roots of Σᵢ wᵢ ∏ⱼ≠ᵢ(y−yⱼ), with moduli between .79 and .89 here. For two ports the reciprocal pole is the single λ above with modulus below .71. The last columns give the smallest absolute pole arguments. The poles lie outside the unit circle, so the response is smooth for real frequencies. Changing which port counts as a return changes the resonance even with identical dynamics. The three propagation lines are unchanged.

## 2a · How much could be missed?

Allow absolute error 10⁻¹⁰ per terminal rate including rounding. The [gain and parked-phase bounds](join_memory.md#precision) give at most 2.4×10⁻⁸ per corrected moment through n=3. Exact singularity cannot be inferred at finite accuracy. Allow **any** positive unit-mass spectral distribution consistent with these moments, including a continuous one.

Let y₀,y₁,y₂ be the unit roots made from the displayed angles, p(y)=∏(y−yᵢ), q(y)=(y−y₁)(y−y₂). On the reported T₃ and T₂ the quadratic forms for p and q respectively have magnitude below 10⁻⁹ and value above 1.11. The errors cost at most the moment allowance times squared coefficient sums, whose unsquared bounds are 5.74 and 4. Thus

    E|p|² < 8×10⁻⁷,      E|q|² > 1.109.

* On angles 0… .0045, the product of the three chord distances exceeds .041, as checked at the nearest endpoint. The total weight there is below **.00048**. This interval covers twice each [independently measured holding gap](../row_02/charged_pair/gap.md), converting the count unit only.
* Outside chord distance .01 of y₀, the contribution to E|q|² is at most 8×10⁻⁷/.01². Inside, |q| ≤ (|y₀−y₁|+.01)(|y₀−y₂|+.01) < 1.78. Thus **over .34** of the weight lies in this first window.

The low-weight limit applies after the common price subtraction. A faint extra line or a mode uncoupled to this port remains possible under the moment bound alone. The separate holding and moving schedules have different spectra. This identifies a discrete charged line on the supplied preparation and schedule. A threshold for a physical coupling at the lightest free charged excitation remains open.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_23
.venv/bin/python -B -m "$p.join_lines"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_join_lines" "$p.test_join_memory"
~~~
