# Does a moving group transport the same energy and momentum?

**On every neutral ordered mode in the stated family, the two measured currents travel at the group velocity.** They predict the response of the ordered interaction to a change of both contact durations. Yet the candidate mass obtained by combining energy and momentum changes along a branch, even at fixed tag count. An independent inventory offset cannot repair that discrepancy.

[Balance law](stress_balance.md) · [Exact identities](test_stress_motion.py) · [Finite three-tag comparison](stress_packet.md) · [Mode amplitudes](../../research/strings/README.md) · [Two sign readings](../../research/tie_price/README.md)

## 2a · One launch family and three instruments

Use the infinite alternating path with n identical neutral uppers, vacancies elsewhere, zero field and unchanged exterior. Use the normalized relative modes at real parameter t. A complete translating mode has a norm per two-site cell. Its integrated readings mean the limit on increasingly narrow normalized packets on that branch. Along an alternating guide two visits advance one sweep, so cells per sweep and sites per visit give the same velocity number. This is an effective path coordinate. Bringing in a registered priority schedule requires the [alignment and counting convention](../calibration/INVARIANT.md). The archive does not supply a physical speed standard.

On separate copies read the two oriented triple sign sums before the even layer. In [the price convention](../../research/tie_price/README.md#price-on-the-exact-modes),

    a = Q_odd  = 2n / (n²/4 + t²),
    b = Q_even = 2n / (n²/4 + (t−1)²).

The [local scores](stress_balance.md) at the centres of the even triples have positive momentum and those at the odd centres have negative momentum. Hence

    Q = (a+b)/2,      P = (b−a)/2.

Independently, sum the active odd rates at the two successive visits on undisturbed copies to obtain D. Separately compare the group shift of terminal address reports or the derivative of the measured two-visit phase with cell momentum. The predictions, without a phase unwrap, are

    v = P/Q = (2t−1)/(n²/2 + t² + (t−1)²),
    D = ab/(a+b),      longitudinal pressure S = Q − 2D = vP.

Thus the integrated stress matrix has entries Q, vQ and v²Q. A single translating component has rank one. For a classical mixture of modes the departure Q S − P² is Q² times the variance of velocity weighted by the positive scores. A packet outside this family needs its own comparison, including boundary and coherence terms. In particular two opposite branches with the same Q and opposite velocities can have zero mean momentum at nonzero pressure.

## 1 · Derive the pressure without choosing a speed scale

Take θ to be the angle of the odd phase exp(−iθ) and c = tan(θ/2). Only θ = π/2 is used in the registered measurements. To differentiate the ordered action, interpolate both layers together. The stay and exchange amplitudes are A = 1/(1+ic), B = ic A. In the [two-site derivation](../../research/strings/README.md#direct-construction-from-two-neighbouring-sites) keep H = −n/2+it and hⱼ = H+j. Replace F(h) by h(h−ic) and wⱼ by (hⱼ−1−ic)/hⱼ. Then

    B + A wⱼ = (hⱼ−1)/hⱼ,    A + B wⱼ = (hⱼ−ic)/hⱼ,
    wⱼ₊₁ = (A + B wⱼ)(B + A wⱼ₊₁).

The last equality checks the occupied neighbour. Multiplying the factors gives, with R(z) = (−n/2+iz)/(n/2+iz),

    exp(iK) = R(t) R(t−c),      exp(−iE) = R(t)/R(t−c).

The relative amplitudes retain geometric gap tails because both ratios |(H+j)/(H+n)| and |(H+j−ic)/(H+n−ic)| are strictly below one for 0 < j < n. In a neighbourhood of each finite parameter they are bounded away from one for fixed n. The pole-free gap expression with ic substituted therefore gives a differentiable normalized relative mode, with termwise derivatives dominated by polynomial factors times geometric tails. The single-tag case has no gaps.

At c = 1, logarithmic derivatives give Kₜ = −Q, ∂K/∂c = b/2, Eₜ = −P and ∂E/∂c = b/2. Since Q > 0, at **fixed K** the correction is dt/dc = b/(2Q). The group velocity is Eₜ/Kₜ. Differentiating the two-visit eigenvalue equation at fixed K against its own normalized mode cancels the two derivatives of that mode by unitarity. The product rule then gives the sum of the two active odd means with the second measured after the first layer. The generators are bounded on a fixed n sector because at most n pairs can move in each word. With dc/dθ = 1 at the registered angle,

    D = dE/dθ at fixed K = b/2 − P b/(2Q) = ab/(a+b).

Differentiating at fixed t instead would miss the last term. Summing the local trace balance over space and averaging over the two visits gives S = Q−2D. The energy flux is the conserved P by symmetry. This proves both predictions on the same propagation. The [Lean check](StressBalance.lean) verifies the final scalar implication conditional on the two currents.

## 2b · A test of the rest interpretation

If Q and P alone were the energy and momentum of the same massive species in one Lorentz frame with this choice of light units, the inferred rest score M = √(Q²−P²) = √(ab) would be constant. On the compact branch at t = 1/2, M₀ = 8n/(n²+1). At either fastest point t = (1±√(n²+1))/2, M/M₀ = √(n²+1)/(2n). For three tags the reading falls from 2.4 to about 1.265. Already near compact rest,

    M/M₀ = 1 − (n²−1)v²/4 + O(v⁴).

Even adding a fixed price C per n-tag preparation and rescaling all momenta by a fixed s cannot make (Q+C)²−s²P² constant on an open interval. Such an equality of rational functions of t would hold identically. At infinity its limiting value is C². Since Q has a positive leading term of order t⁻² and P is of order t⁻³, equality forces C = 0. At compact rest the value is then positive, a contradiction. This algebraic argument needs no access to the other branch.

This excludes that assignment of relativistic mass for the whole family. A change of internal excitation with t, additional stresses or a different momentum calibration could give other readings. The previous [inertia test](../calibration/INERTIA.md) also places compact rest at a band maximum. These results supply a moving longitudinal stress and a check on its domain. They do not calibrate a physical mass, a 3+1D metric or a gravitational coupling.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_stress_motion"
~~~
