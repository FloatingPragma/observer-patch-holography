# Recover the GH preparation from two distant colour readings

**At cut 12, C and D can recover the initial GH odd frequency from just the A and D launches.** A common unknown efficiency cancels. Even if the apparatus mixes the five launch amplitudes in an unknown fixed way, two distinct panels determine both source settings and their relative efficiency. A separate early contact checks the inference.

[Calculated reports](colour_modes.json) · [Inversion](colour_modes.py) · [Checks](test_colour_modes.py) · [Exact colour transfer](exchange_form.md) · [Matched relay](relay_entropy.md)

## 2a · Two calibrated launches

Use the [nine-holder colour comparison](rim_shift.md) on Level 202, run `level202-r3000`, manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. The contacts are registered. All readings below are predictions on matched follow-ups. At cut 1, G and H draw different names with probability 2p in a common basis from the [four-basis lottery](relay_entropy.md). Use 1/6 ≤ p ≤ 1/2. Send the equal superposition of the two polarizations at A on one bank of copies, at D on another. Count each observer's continuing writes including waits. At 12 add the signed sum-minus-difference means of C and D, counting misses as zero. Call the two results A and D by their launch names.

For d=p−1/3 the exact CD form gives 1536 times the two means as 624−30d and 380−93d before multiplying by the same positive efficiency. Thus

    R = D/A,       p = 1/3 + (380−624R)/(93−30R).

One nonzero mean with arbitrary unknown positive gain cannot identify p, since that gain can reproduce it at any nearby setting. For the receipt, A=.32369792 and D=.19388021 give p=5/12. The C launch predicts C/A=(212−45d)/(624−30d), giving .10846354 for C. If both A and D are within .0001 of these ideal means, the ratio error is below .00050 and the p error below .0043. These are required tolerances.

**Same input, earlier reports.** On fresh copies at the D launch read the sign at D just before DG at cut 3 and at H after GH at 5. Their ideal means are 1/4 and (1+3p)/32. The [relay channel](colour_ruler.md) gives

    H₅/D₃ = (1+3p)/8 = 3s/4,      s=(p+1/3)/2.

Indeed the launch gives probability 1/4 for the sum polarization at D after CD then DE. The rest at D is the blank colour. The initial GH lottery is invariant under joint rotations and independent of D. Its DH channel therefore scales every traceless contrast by the same gain. The test propagates the full senders separately. This early ratio needs matched receiver calibration. For the held example it is 9/32, predicting GH contact odd fraction s=3/8 and match frequency F=1/3+s/2=25/48 in the [pure-input relay](relay_entropy.md).

## 2a · Unknown fixed mixing

Let K(p) be the Hermitian form for the pooled CD reading on ABCDF. The endpoint matrices K(0) and K(1) are positive semidefinite of rank three. Their stacked rank is three, so all interpolants have the same two-dimensional null space. The endpoints here are algebraic checks. The trial uses only the stated lottery. On the three-dimensional quotient, the ABC principal determinant is

    det K(1/3+d)|ABC = (6488−7440d+945d²)/4194304.

Consequently the generalized eigenvalues relative to K(1/3) are 1, 1−a d, 1−b d. Here a=.1454698465 and b=1.0012625826 are the ordered roots of 6488x²−7440x+945. Call these directions quiet, slow and fast by their fractional loss per unit p.

Allow measured forms Bᵢ=gᵢ T† K(pᵢ) T with arbitrary positive gᵢ and fixed complex T of full rank on the quotient. The comparison applies to any fixed invertible mixing of all five amplitudes. Choose three commands whose reference form is positive definite, trying other triples if needed. The three resulting columns of T span the quotient. Obtain each 3×3 form from its three single commands and six normalized pair sums with relative phases 1 and i. The real sum gives the real off-diagonal entry after subtracting the average of the singles. The i sum gives its negative imaginary part. Score any losses as zero on the same trial denominator. Renormalizing after an unknown attenuation depending on the command would generally break this quadratic prescription.

**Neither preparation has to be known.** Write dᵢ=pᵢ−1/3. For two distinct settings, the three generalized eigenvalues of the second panel relative to the first are

    ℓₓ = (g₁/g₀)(1−x d₁)/(1−x d₀),      x = 0,a,b.

The congruence T cancels. The quiet value ℓ₀ is one extreme. Its relative distance to the middle is

    J = (ℓₐ−ℓ₀)/(ℓᵦ−ℓ₀) = a(1−b d₀)/[b(1−a d₀)].

The last expression decreases through [.1240,.1656] as d₀ increases across the allowed interval. The smaller outside gap therefore identifies the quiet end, including in reversed order. Recover

    d₀ = (a−b J)/[ab(1−J)],      d₁ = d₀+(1−ℓᵦ/ℓ₀)(1/b−d₀).

An identical source gives no separation. A single unknown form with arbitrary fixed mixing also cannot locate p. Every positive definite form on the quotient is congruent to every other.

The example sends the first three columns of .7 I + .2i times the cyclic shift on five inputs, with separate panel efficiencies .7 and .9. It gives ℓ₀=1.285714, ℓₐ=1.224846, ℓᵦ=.917970, recovering p₀=1/6 and p₁=1/2. For absolute error ε per score the reconstructed matrix error is below 7ε in operator norm by row sums. Here the first matrix has minimum eigenvalue above .0125. By the extremal quotient principle, each generalized eigenvalue moves at most 7ε(1+1.29)/(.0125−7ε). At ε=10⁻⁷ this is below .00013. With span above .367, J moves less than .00083 and the p₀ error is below .0072 using the derivative of the inverse. The exact inversion rejects values outside the interval. With uncertainty compare the entire error interval to the admitted range.

## A withheld reading and a failure control

Keep the three unit command vectors from that diagonalization. On a third setting divide each score by its first-panel score. Infer p using only the quiet and fast ratios in the second inversion above. Predict the slow score from ℓₐ. The central setting gives .06665530 and the held p=5/12 gives .06584727, each within 10⁻¹² numerically. The control attenuates the slow command amplitude by .8 on the third panel only, preserving the other two. This is a linear contraction including failed transmissions. It gives .04214225, rejecting fixed mixing. A coordinated drift imitating all three mode gains could evade this test.

**Entropy and geometry.** In the [specified parity register](relay_entropy.md), H=h(s) and Z=(1−s) ln 6+s ln 3 give stationary H+Z at s=1/3. The same formula is the full GH entropy for uniformly mixed sectors. The polarized D launch need not give those sectors. For example at p=1/3 after DG, the G marginal is half uniform plus half the incoming D marginal, which is biased. Use a common rotation average or the calibrated relay ensemble before inferring the full entropy. This test identifies a source frequency independently of the common gain. No premise converts this colour loss into a physical area, travel time or gravitational strength.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -W error -m "$m.colour_modes"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_colour_modes"
~~~
