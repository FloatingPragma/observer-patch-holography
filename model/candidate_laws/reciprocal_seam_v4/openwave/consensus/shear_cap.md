# Two boosts of the same shear at finite radius

For the [signed preparations](shear_source.md), doubling the two spatial boost components predicts **4.0112764** times the entropy slope on a cap of areal radius 1/80. The leading small-ball prediction gives 4. Both tests use one common gain.

[Calculation](shear_cap.py) · [Numerical controls](shear_cap.json) · [Checks](test_shear_cap.py)

## 2a · Which answers carry the sign

Keep C's and D's common sign hidden and difference the + and − arms as before. A held pair of queries on the same 17-appointment finite table uses P=(1,−1,1)/16 and Q=(0,1,−1)/16. The signed joint means are ±.00333351849, twice the right-side value. Independent sign erasure gives zero. This checks the profile. The following cap predictions require the separate uniform angular field limit, coherent displacements and calibrated clocks.

## 2b · Which clock and region to compare

Use the unit de Sitter metric m⁻²(−dm²+dX²), Φ=mψ and centre (m₀,p)=(1/2,(1/16,0,0)). Write (γ,b) for the observer's orthonormal velocity, γ²=1+|b|², in increasing-m order. A cap on its time-symmetric slice has proper radius asin a and tips at signed proper times ±atanh a. With q=√(1−a²), d=1−γ²a²>0 the [tilted-cap map](../row_26/tilted_cap.md) gives

    m± = m₀ q/(1∓γa),       X± = p ± m₀ a b/(1∓γa),
    M = m₀ q/d,             P = p + m₀ γ a² b/d,
    R = m₀ a/√d,            U = (γq,b)/√d.

Here (M,P) and R are the flat diamond centre and radius. C samples the **flat** line (M,P)+TU with T=R tanh(s/2) and uses the [clock filters](../row_26/current_ball.md) on ψ=Φ/m, including the time Jacobian dT/ds and its square for the three comoving gradients. This requires calibrated event access, gain and derivatives. The line generally differs from the original geodesic. On this line the proper interval is dT/m. Neither the modular parameter s nor a guide appointment by itself measures that interval. The replay requires |m−1/2|+|X|<1/10 at both tips, sufficient for all directional delays by causality. It withholds a=1/32 at b=(0,2,2) for this chosen window.

The signed flat stress contraction at the original centre is D=b_z(p_x b_y−p_y b_x). The displacement P−p parallel to b drops out, so the mapped contraction is D/d. The squared-field difference vanishes throughout, cancelling the scalar rim. Using the flat affine stress integral and [number flags](count_flag.md) gives slopes in nats per unit squared drive

    K = (8π²/15) R⁴ D/d = (8π²/15) m₀⁴ a⁴ D/d³,
    parity limit = 7K/8.

D's independent check integrates the curved stress. At areal radius r take direction cosine u about b and transverse unit e. With qᵣ=√(1−r²) the embedded section gives m=m₀/(qᵣ−|b|ru), X−p=mr(γu b̂+√(1−u²)e). The spatial part of the unit normal is n=m(b+γ(X−p)/m₀). Integrate m² n_z(X_x n_y−X_y n_x) against 2π(qᵣ−q)r² dr dΩ/(a qᵣ). This uses the covariant m² stress factor. The tests compare the integral with the mapped clock covariance.

At a=1/80 the two K values for b=(0,1,1),(0,2,2) are 5.02701×10⁻¹⁰ and 2.01647×10⁻⁹. The residual K₂−4K₁ is 5.67×10⁻¹². Measured slopes with absolute errors ε each can reject the leading ratio when the observed residual exceeds 5ε in magnitude. Holding the second boost and halving a predicts .24991209 times the first slope. Reversing b_y alone flips the sign, and rest gives zero. These are supplied-geometry comparisons. The calculations establish neither this experimental precision nor an independent area response.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.consensus
.venv/bin/python -B -W error -m "$m.shear_cap"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_shear_cap"
~~~
