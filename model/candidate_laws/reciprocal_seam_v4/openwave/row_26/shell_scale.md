# Can two blank rims set the strength before the pulse?

**Yes for an area term with a controlled bending correction.** A shape comparison made entirely without the source would determine the conversion from area to entropy. A single extra boundary term could instead double both predicted accelerations while leaving *every* de Sitter blank unchanged. Identifying the physical boundary entropy therefore matters even with exact geometry.

[Calculation](shell_scale.py) · [Control values](shell_scale.json) · [Checks](test_shell_scale.py) · [Two-radius source](shell_readout.md) · [Independent strain comparison](shear_gain.md)

## 2a · Which reading has to be added?

Use C and D on the [same reference slice](cap_curvature.md) as the compact pulse. D measures proper normal displacement and holds three-volume fixed. C measures the entropy Z of the proposed boundary contribution in nats on each shape. This needs a separately identified register and subtraction rule. It cannot use the pulse, an assumed area conversion or a measured pull to set its gain.

The [prepared v4 signs](shear_gain.json) supply an ordered scalar response, −1 on the first sweep in that convention. They supply no Z. Reuse the twelve **supplied** directions of that comparison to check the geometry of the proposed detector. No physical normal displacement or additional measurement on those guides is claimed.

Take the unit de Sitter horizon for length. At reference areal radius r, move the rim by a proper distance

    ℓ(n) − asin r = t f(n) + c(t),     f(n) = √(5/(16π)) (3n_z²−1).

Here c(t) keeps the volume exactly fixed. It exists locally because the volume derivative under a constant shift is 4πr². Its first derivative vanishes because f has zero mean. Measure D(r)=Z″(0)/4. For a centered difference with step h and absolute error e on each entropy, the D error is at most e/h² + h² sup|Z⁽⁴⁾|/48, assuming exact shape control and a bounded fourth derivative. The step cannot be taken arbitrarily small at fixed precision.

## 2b · Eliminate an offset and a bending cost

Consider the restricted calibration

    Z = C(volume, topology) + η Area + ζ ∫ |B°|² dA,

where B° is the trace-free part of the rim's spatial second fundamental form. Require the same coefficients on all rims. For the unit spatial three-sphere write the metric dℓ² + sin²ℓ dΩ². The area element of the graph is sin²ℓ √(1+|∇ℓ|²/sin²ℓ) dΩ. Differentiating twice, eliminating c″ with the volume constraint, gives

    Area″ = ∫ (|∇f|²−2f²) dΩ = 4,
    (∫ |B°|² dA)″ = (2/r²) ∫ |(Hess f)°|² dΩ = 24/r².

Derivatives inside the integrals are on the unit two-sphere. The unperturbed B° vanishes. In its first derivative the curvature and uniform bending terms are pure trace, leaving the trace-free Hessian divided by r² in an orthonormal frame. With z=n_z and c₀=5/(16π), the integrands |∇f|² and |(Hess f)°|² are 36c₀z²(1−z²) and 18c₀(1−z²)². The twelve-direction average integrates these quartics exactly. Using just the coordinate axes gives an apparent area second derivative of **−5**. The tests also integrate finite nonround graphs independently. Twelve samples of an arbitrary unknown entropy density would not suffice.

Thus D(r)=η+6ζ/r². One radius leaves a free coefficient. Two give a calibration and the third checks it,

    η = [4D(1/2)−D(1/4)]/3,
    D(3/8) = [7D(1/4)+20D(1/2)]/27.

An error bound ε per D costs at most 5ε/3 on η. With positive η and the [paired balance and vacuum exterior](shell_readout.md), the bending correction has zero first derivative at the round reference. This would predict μ=E/(4η) and inward correction μ/r² per unit drive. A bounded η error transfers by inverting both positive endpoints.

## The ambiguity even a perfect blank misses

As a control allow an additional ξ ∫ W∥ dA, with W∥ the ambient spacetime Weyl tensor evaluated on the orthonormal tangent two-plane, in the sectional-curvature convention. It vanishes on any surface in **any conformally flat background**, including both [gain pilots](two_tails.md) under their metric interpretation. All these calibrations return the same η for any ξ.

In the spherical vacuum shell, F=1−r²−2tμ/r to first order. The angular sectional curvature is (1−F)/r² by the spherical Gauss identity. The vacuum Ricci contribution is 1, so δW∥=2μ/r³. The reference Weyl tensor vanishes, so adjusting the rim to fix the volume makes no further contribution. The added entropy derivative is 8πξμ/r. Multiplying by r/(2qᵣ) in the paired balance and subtracting gives, with xᵣ=1/qᵣ,

    4πη μ (xᵥ−xᵤ) = π E (xᵥ−xᵤ) + 4πξ μ (xᵥ−xᵤ).

Only η−ξ enters the inferred strength in these units. More spherical radii or pulse widths preserve this ambiguity. With illustrative η=2 and ζ=1/96, the blank D readings are 3, 22/9 and 9/4. On the wide pulse E=14.202166, ξ=0 and ξ=1 would give inward coefficients at radius 1/2 of 7.101083 and 14.202166. Both have a fourfold increase at radius 1/4.

This control tests identification of the entropy term from blanks. It does not construct two complete gravitational actions or modify the [area-only stationarity premise](short_proof.md). A proof that the calibrated area term exhausts the relevant boundary variation, or an independent comparison sensitive to tidal curvature, must bound this ambiguity. Absolute strength on v4 remains open.

## One independent calibration before the pull test

**A single pair of equal-volume surfaces would distinguish ξ in this enlarged family.** Choose a vacuum patch with independently surveyed tides, at rest on a momentarily time-symmetric slice. Keep Ric=3g at each rim and the same entropy rule. For a smooth connected spherical boundary measure area A and the two principal curvatures on that slice, for example by measuring first-order changes of the two transverse lengths on nearby parallel surfaces. Let H be their sum, Q=∫|B°|² dA, and J=∫W∥ dA. The Gauss equation gives

    J = 4π − A − ∫ H² dA /4 + Q/2.

Indeed the integral of intrinsic Gaussian curvature is 4π. The ambient tangent sectional curvature is 1+W∥, with no correction from the extrinsic curvature of the rest slice. The product of the rim's principal curvatures is H²/4−|B°|²/2. Thus D can report J from the geometry alone. C supplies the independent boundary entropy. For two shapes of the same proper volume,

    ξ = (ΔZ − η ΔA − ζ ΔQ)/ΔJ.

Any resolvable ΔJ suffices. In exact de Sitter even an arbitrarily distorted pair has ΔJ=0. A second nonzero tidal setting would test transfer of the same coefficients.

**Finite control.** Take the product of two-dimensional de Sitter space and a two-sphere, both of sectional curvature 3. Each factor has Ric=3g and mixed sectional curvatures vanish. At the time-symmetric slice the spatial metric is a line times this two-sphere. If the rim normal has component n along the line, its tangent plane projects onto the sphere with area factor |n|. Thus W∥=3n²−1 independently of the surface survey.

From a common centre set the proper radial extent to R[1+t f(z)+c(t)] where z is the direction cosine along the line, f=3z²−1 and c holds the proper volume fixed. In the calculation R=1/4 is a **proper** radius. For t=−.05 and .05 both volumes are .06463609. The direct tangent-plane integrals are .13225842 and −.11245700. The independent principal-curvature formula agrees to within 10⁻¹² numerically. The resulting |ΔJ|≈.24472 separates ξ=0 from ξ=1 even with .05 absolute error on the entire numerator and .05 on ΔJ. Those errors would give disjoint predictions for the measured numerator. Shape matching, entropy subtraction and uncertainty in η and ζ must be included.

The separation persists for small deformations by an analytic bound. At t=0 put x=√3 R√(1−z²), s=sin(x)/x, and average uniformly over angles. The reference area element is R²s dΩ. Holding volume gives c′=−⟨sf⟩/⟨s⟩. The unit normal tilts by −∇f on the direction sphere, so n′=−6z(1−z²). Differentiating the area and the projection yields

    J′/(4πR²) = ⟨(s+cos x)(f+c′) f − 36s z²(1−z²)⟩ < −2.98.

For 0<R≤1/4 use s≥31/32, |c′|≤1/31 by ⟨f⟩=0 and ⟨|f|⟩≤1, ⟨f²⟩=4/5 and ⟨z²(1−z²)⟩=2/15. This is a control geometry, not a recovered v4 patch. Transferring its information to the original probe requires the same local coefficients and no other varying terms. The angular controls do not establish this hypothesis.
