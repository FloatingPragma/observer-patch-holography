# The finite free-ruler exclusion

The certificate excludes a cold-source cap within one late-time background family and one explicitly covered data region. It does not claim the best numerical fit is the global minimum.

## Observables, region and external envelope

Let Y be the released thirteen-coordinate DESI distance vector and C its full covariance. Model predictions p must satisfy

    (p−Y)ᵀ C⁻¹ (p−Y) ≤25.

Each of the three stellar-age rate predictions lies within2.65 times its quoted combined error. The DESI covariance is a Gaussian compression, and the age-rate errors are treated as Gaussian marginals with statistical/systematic variances added. The coverage is conditional on those approximations and on the external physical-density envelope: baryons≤0.02383, nonbaryonic neutrinos≤0.003, radiation≤0.00005. No joint probabilistic coverage for that external envelope is asserted.

The thirteen-dimensional ellipsoid has its thirteen-dimensional Gaussian probability. Fitting cosmological parameters does not change that confidence-region dimension. The age/BAO cross-covariance need not be known: the union bound holds for every dependence consistent with the given marginals. The exact rational tail calculation in `coverage.py` gives joint coverage above0.9526362111. It uses the identity π=16atan(1/5)−4atan(1/239), alternating-series bounds for arctangent and exp(−x), a rational lower square-root bound, and

    P(Z>a) < φ(a)(a²+2)/(a³+3a).

For the last inequality define I_k=∫₀∞tᵏ exp(−at−t²/2)dt. Integration by parts gives I₁=1−aI₀ and I₃=a²+2−(a³+3a)I₀>0. The χ²₁₃ tail at25 follows from the exact half-integer gamma recurrence and the same bound at a=5. All displayed coverage comparisons in that script are rational inequalities, rather than rounded tail probabilities.

## All backgrounds reduce to a bounded linear region

Write h=H₀/100 and

    E²(x)=1+Ω_m(x³−1)+Ω_k(x²−1)+Ω_r(x⁴−1),

with Ω_m,Ω_r≥0 and Ω_Λ=1−Ω_m−Ω_k−Ω_r≥0. Curvature is initially signed. An extra/baryon cap q implies physical matter ω_m≤M=(1+q)0.02383+0.003. Physical radiation is at most R=0.00005.

Let G_i,U_i be squared lower/upper age rates in units100km/s/Mpc. Existence of one h requires G_i E_j²≤U_j E_i². The matter and radiation caps also require

    G_i Ω_m ≤M E_i²,    G_i Ω_r ≤R E_i².

Each inequality is linear in(Ω_m,Ω_k,Ω_r). Projecting the full data ellipsoid onto one coordinate gives its five-error marginal interval[l_i,u_i]. A positive free ruler A obeys l_i² E_i²≤A²≤u_i² E_i² at each radial coordinate, so every pair gives the additional linear inequality l_i² E_i²≤u_j² E_j². This is a necessary relaxation of the full ellipsoid, with no separately chosen radial confidence level.

For P_i=(H(z_i)/100)² and x_i=1+z_i, the exact identity

    h²=P_i/x_i²−ω_m(x_i−1)+ω_Λ(1−1/x_i²)−ω_r(x_i²−1)

gives h²≥G_i/x_i²−M(x_i−1)−R(x_i²−1). Its largest lower bound is positive. Thus Ω_m≤M/h_min² and Ω_r≤R/h_min². Also Ω_k≤1.

For q=1 the recorded rational dual combination of the linear inequalities proves Ω_k≥0.0003741682416074. If Aθ≤b, its weights λ≤0 satisfy Aᵀλ=(0,1,0) exactly and λᵀb>0. Therefore Ω_k=λᵀAθ≥λᵀb. The negative-curvature and flat branches are excluded by this necessary relaxation, rather than removed as a convenience. The remaining family lies in the recorded finite positive-curvature box. The smaller11/32 family is a subset of this q=1 family.

## Distance bounds and exact separating inequalities

For every box, the unscaled physical distance shape is

    I(z)=∫₀ᶻdt/E(1+t),
    f_M=sinh(√Ω_k I)/√Ω_k,
    f_H=1/E(1+z),
    f_V=[z f_M² f_H]^(1/3).

The limit at Ω_k=0 is I. Since each coefficient(xⁿ−1) is nonnegative, the density endpoints bound E² pointwise. Composite Simpson integration bounds the endpoint integrals using their fourth-derivative remainder. For P>0,

    |(P⁻¹ᐟ²)''''| ≤(105/16)P'⁴/P⁹ᐟ² +(45/4)P'²P''/P⁷ᐟ²
                     +(9/4)P''²/P⁵ᐟ² +3P'P'''/P⁵ᐟ² +(1/2)P''''/P³ᐟ².

Every term is positive on this domain and is bounded outward on each panel. The Simpson remainder per panel of width d is at most d⁵ sup|f''''|/2880. The covariance checker uses the released decimal inputs as exact rationals. Square roots and basic binary64 arithmetic receive outward next-representable bounds; positive reductions receive the finite gamma bound for their addition count. Cube-root endpoints are checked by exact rational cubing. The positive power series for the curvature distance uses twelve terms and its explicit geometric tail bound. No unbounded sound-ruler value is cut off: p=A f for every A>0.

Each final shape box has rational distance bounds l≤f≤u. Its integer witness w is checked by the exact inequalities

    max(l≤f≤u) w·f ≤0,
    w·Y>0,    (w·Y)²>25 wᵀCw.

The first inequality gives w·p≤0 for every positive ruler A. The last two require w·p≥w·Y−5sqrt(wᵀCw)>0 throughout the data ellipsoid, a contradiction. Floating optimization only proposes weights; all three certificate inequalities are checked rationally. A linear leaf is rejected by an exact violated necessary inequality. Every binary split has two children meeting at one recorded dyadic endpoint, so the tree covers its full initial box. The certificate contains25 linear leaves and103 cone leaves, joined by127 splits.

## Positive and radial-projection controls

The full-vector witness has Ω_m=0.3, Ω_k=0, h=0.7, physical radiation0.000042 and ruler145Mpc. Its full quadratic form is enclosed by[10.7769061,10.7769115], and all age inequalities hold exactly after squaring. Its extra/baryon ratio under the stated decomposition is5.54855. This is a feasibility control, not an OPH source prediction.

A different allowed physical point has Ω_m=0.186, Ω_k=0.64, Ω_r=0.0002 and h=0.432. Its extra/baryon ratio is0.3307622, below11/32. After a disclosed radial-only ruler calibration, its radial projection has quadratic form[23.5166584832678,23.5166584832709], inside the same threshold25. The projection uses the six-coordinate marginal covariance, not the corresponding precision-matrix block. Its full-vector quadratic form exceeds551.704. Thus the remaining correlated transverse/DV coordinates add decisive information under the same confidence construction. There is no change of error widths between the radial witness and full-vector test.

The result excludes the unit-source and smaller budgets in this expansion family. More source stress, another independently predicted expansion law or a revised physical density envelope would be a different empirical hypothesis. The argument supplies no reason to treat the observed distances as invalid.
