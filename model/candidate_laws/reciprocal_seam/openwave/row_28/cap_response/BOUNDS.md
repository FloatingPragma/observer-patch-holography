# How the observers can bound a nearly pure response

Take orthonormal zero-sum combinations on the cap. In the supplied Gaussian reference let X and P be the covariances of the potential and the centred flux after conditioning. Their symmetrized cross block vanishes. A probe u scores flux shifts. Its numerator J is the inverse of the modular energy form contracted against u twice. The [disk denominator](../area_identity/README.md) uses exactly the same total-flux constraint. Both computations below use dimensionless action units.

## The cap alone

Write B = √P X √P, z = √P u and

    g(t) = 1 / [√t log((√t+1/2)/(√t−1/2))],    g(1/4) = 0.

Then J = zᵀg(B)z. In fact a canonical rescaling sets the flux covariance to one and the potential covariance to B. Diagonalize B. A mode of symplectic eigenvalue ν = √t has modular energy spacing log((ν+1/2)/(ν−1/2)). Its flux coefficient is ν times this spacing. The formula follows by inversion, with zero inverse on a pure mode. This is equivalent to the [Collider conditional reduction](https://github.com/muellerberndt/large-defect-collider/blob/a8956f09caa3c7cb2e6d4749a9d2a7e202171e27/science/sphere_vacuum/caps.py#L197-L206).

The function g is increasing, concave and between zero and one on t ≥ 1/4. Its reciprocal is the integral of 1/(1−x²/(4t)) over 0 ≤ x ≤ 1. Thus g is the harmonic mean of positive concave functions of t. The harmonic mean is the infimum of the integrals of (1−x²/(4t))h(x)² over profiles with integral of h equal to one, by Cauchy–Schwarz. This proves the assertions, extending to the endpoint by continuity.

For a trial vector v and λ > 1/4, every secant through λ has slope at most g(λ)/(λ−1/4). Apply the spectral theorem. The error replacing g(B)√P v by g(λ)√P v is at most that slope times √‖P‖ ‖(XP−λI)v‖. For any list of trials put r = u − Σv and w = Σg(λ)v. Then

    J = wᵀP(u+r) + error + (√P r)ᵀg(B)(√P r).

Bound the error by the sum of the preceding bounds times √‖P‖ ‖u+r‖. Jensen bounds the last term between zero and m g(n/m) where m = rᵀP r and n = rᵀPXP r. If m may vanish use m itself as the upper bound.

The [reader](certify.py) allows an entry error of 1/G with G = 10¹³. Each block error in operator norm is at most δ = dimension/G. With x,p upper bounds on the rounded matrix norms, XP changes by at most δ(x+p+δ) and PXP by at most δ(p+δ)² + xδ(2p+δ), by expanding the products. Integer arithmetic gives the measured residuals. Trial vectors can be chosen with a numerical eigensolver. They need no eigenvector accuracy assumption. Intersecting valid bounds from different prefixes can only improve the result.

## What comparing both sides changes

Let A = X, B now denote the outside potential covariance, and C the measured cross block, with the constant on each side removed. On the specified pure Gaussian branch the flux covariance is the inverse of the joint potential block divided by four. Conditioning the one relative total flux removes its conjugate potential by marginalization. This follows by block inversion or by restricting the Gaussian wavefunction in the flux representation. Hence

    4P = (A − C B⁻¹ Cᵀ)⁻¹.

Let T = A⁻¹ᐟ² C B⁻¹ᐟ². In coordinates where the potential covariance is one, the flux covariance is (I−TTᵀ)⁻¹/4. A singular value s of T corresponds to ν = 1/(2√(1−s²)). With z = A⁻¹ᐟ²u this gives

    J = zᵀF(√(TTᵀ))z,       F(s) = 1/[4h log((1+h)/s)],       h = √(1−s²).

Take F(0)=0. The [joint reader](complement.py) checks ‖XP‖∞ < 1/2 with entry errors included, so s < 1/√2. On [0,0.7072], F < 1/2 and sF′ = F(s²/h² + 1/(h log((1+h)/s))) < 1.5. For any trial t in that interval with t positive, every secant through t has absolute slope at most 3/t. Use the derivative bound above t/2, and the range bound below it.

Both potential blocks are bounded below by mI where m = 1/(6 times the maximum chart face area). In the [Gaussian ground](https://github.com/muellerberndt/large-defect-collider/blob/a8956f09caa3c7cb2e6d4749a9d2a7e202171e27/science/sphere_vacuum/vacuum.py#L102-L122) the frequency ω satisfies ω² = λ(1−λ/36) ≤ 9. On a zero-sum contrast the vector divided by square roots of face areas is orthogonal to the removed mode, whose entries are those square roots. Its squared norm is at least the original squared norm divided by maximum area. The covariance weights 1/(2ω) therefore give the bound.

For a trial (v,w,t) on the two sides, directly compare the covariances of the joint contrasts with each local reading. Bound the combined norm of Cw−tAv and Cᵀv−tBw by ρ. Applied to (√A v, √B w), the symmetric matrix with off-diagonal blocks T and Tᵀ has residual at t bounded by ρ/√m. Its absolute value has first block √(TTᵀ). By the secant bound, replacing F(√(TTᵀ))√A v by F(t)√A v costs at most 3ρ/(t√m). No division by a near-zero *squared* gap is necessary.

Write eᵢ = √A vᵢ and z = Σaᵢeᵢ + r. The measured mismatch u−AΣaᵢvᵢ bounds ‖r‖ by its norm divided by √m. Expand J in order. Each trial contributes aᵢ times the inner product of its transformed eᵢ with

    dᵢ = aᵢeᵢ + 2 Σ(j>i) aⱼeⱼ + 2r.

The residual cost above is multiplied by |aᵢ| ‖dᵢ‖. The last term lies between zero and ‖r‖²/2. The Gram counter supplies an entrywise bound ε on |eᵢ·eⱼ−δᵢⱼ|. For the coefficients y of dᵢ−2r this gives ‖dᵢ‖ ≤ √(‖y‖²+ε‖y‖₁²)+2‖r‖. Since eᵢ·z = vᵢ·u, the nominal contribution is aᵢF(tᵢ)(2vᵢ·u−aᵢ). The additional error is bounded by |aᵢ|F(tᵢ)ε(2‖a‖₁+‖y‖₁). No exact orthogonality is assumed.

## Resolution and scope

The stored counters are expectations rounded to the declared grid. For the joint comparison each residual is measured as a single contrast per coordinate, allowing one division on that comparison. The receipt keeps the sum of squared outward endpoints. This precision would require its own calibration for sampled signals or separate large readings subtracted afterwards. The singular value decomposition chooses the contrasts. It supplies no error guarantee. Scalar logs and roots use 65 decimal digits with a further outward division at reporting precision. The [tests](test_response.py) check the size of the digitized probe conversion. The bounds are conditional on the specified covariance errors, reference and profile calibration. There is no certified error on the simulation producing those means or on the physical interpretation.
