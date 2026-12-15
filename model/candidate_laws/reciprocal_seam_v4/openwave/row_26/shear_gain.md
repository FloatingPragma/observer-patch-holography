# Could observers calibrate gravity without weighing a source?

**A signed comparison between two changes of distance would suffice in one specified effective theory.** The scalar reference can be read from prepared v4 colour signs. A [six-holder survey](strain_span.md) distinguishes all five local changes of shape, yet fails the required rotation test. The independent metric signal remains open.

[Common action and limits](shared_metric.md) · [Execution](shear_gain.py) · [Numbers](shear_gain.json) · [Checks](test_shear_gain.py) · [Finite normalization proof](ShearGain.lean) · [Test at two positions](shear_distance.md)

## 2a · What to compare

C follows a geodesic in a unit de Sitter vacuum. Two infinitesimally close, freely falling neighbours, initially comoving along x and y, provide orthogonal arms. C compares their instantaneous proper lengths Lₓ and Lᵧ in the same local rest frame. Operational use needs a calibrated short-range limit, common event labels and removal of initial relative velocities and non-tensor signals. D repeats the comparison with the arms rotated by θ. Use the expanding chart τ=−log m on the central reference clock. Compare the readings

    Q_D = −m⁻² d log(Lₓ/Lᵧ)/dτ,        D = (xxᵀ−yyᵀ)/2.

An isotropic variation of all the distances drops out. In synchronous coordinates with spatial metric m⁻²(δᵢⱼ+hᵢⱼ) and comoving worldlines this is D:h′/m to first order, where prime is ∂ₘ. The metric hypothesis uses its transverse traceless part. Separating this part by spatial comparisons is an experimental obligation.

Take two overlapping time windows f and f′ on fresh preparations. Write [X(f),X(f′)]/i for their signed order comparison, using the expectation of the commutator. It requires a phase-sensitive instrument or an independently calibrated linear response. Two terminal real numbers from an ordinary distance log cannot supply it. A single window commuted with itself gives zero. An independent scalar reference uses the [flat canonical field](../row_28/current_field.md) differentiated in m at the same position. Form

    R = ⟨[Q_D(f),Q_D(f′)]⟩ / ⟨[ψ′(f),ψ′(f′)]⟩.

The alternative with the variance of one smooth window would also require a common vacuum preparation. The commutator uses the normalization of linear dynamics. Reversing time orientation reverses both signs.

## 2b · Why this would determine a coupling

Adopt the [single metric action](shared_metric.md) and its canonical linear tensor sector in units c=ℏ=1. The leading quadratic action for h, summed over both indices, is

    I₂ = (1/8κ) ∫ m⁻² [(h′)²−(∇h)²] dm d³r.

See [Baumann, section 12.3](https://arxiv.org/pdf/0907.5424#page=60). Here each polarization has squared tensor norm **one**. The scalar and tensor must use the same action unit. For nonzero spatial frequency k let ψ″=−k²ψ and v=mψ+ψ′/k². Then v′=mψ′, v″−2v′/m+k²v=0 and each Wronskian is multiplied by m². A polarization h=g v has conjugate momentum h′/(4κm²). Unit canonical normalization forces g²=4κ. The [Lean proof](ShearGain.lean) checks these algebraic implications. Only the derivative is used. No homogeneous tensor mode or unsmeared long-wavelength field variance is required.

At one spatial position and in a uniform sky the transverse traceless projector averages to 2/5 times the identity on the five-dimensional symmetric traceless subspace. Indeed it is rotation invariant there and has trace two. With D:D=1/2 this gives

    R = 4κ/5,       R(θ)/R(0) = cos(2θ),       G = 5R/(32π).

The angular statement uses a coplanar rotation with one arm pair fixed. For this integral twelve directions suffice exactly. At the normalized cyclic permutations of (0,±1,±φ) with φ the golden ratio, the second moment is 1/3 per component, the fourth moment 1/5 and the mixed fourth moment 1/15. The projector has degree at most four in the direction. Using just the three axes gives eigenvalues 1/3 and 1/2 in place of the common 2/5. A [separated test](shear_distance.md) distinguishes a tensor from five scalar copies which could pass every coincident rotation test.

## What the v4 turns actually give

At the centre use f=exp[1−1/(1−u²)] for |u|<1, zero outside, u=4(m−1/2). The [two-path preparation](../row_28/guide_current.md) supplies a signed contact 2 Im W₁=−1 with all later imaginary contacts zero. For N sweeps per unit delay, each sweep costing two continuing records, the normalized scalar denominator divided by i is

    (1/4π) Σⱼ f′(j/N) [f″((j+1)/N)−f″((j−1)/N)]
      → −∫ (f″)² dm / (2π).

Computing **all** lags from terminal signs gives −680.579 at 64, −805.797 at 256 and −812.992 at 512, with limit −815.434. Only the first contact is needed to reproduce the finite sums. Freezing turns gives zero. The [tests](test_shear_gain.py) also reverse the phase reference. Supplying the two polarizations and their directional weights reproduces the angular factors for this construction. Those weights are part of its apparatus.

## What the horizon would require

If the same area coefficient η=2π/κ accounts for an entire horizon entropy S=4πη with **no offset**, then 5RS=32π². Using the [nominal Level 202 census](../row_28/census.md) as S=NₕP★/4 gives a conditional R≈1.875 × 10⁻¹²¹ in horizon units. This uses the declared full design. No journal duration, angular response or sensitivity at this scale was measured in the slice.

A minimal trial assignment takes the arithmetic mean of Nₕ independent differentiated raw currents **for each polarization**, with a common gain χ. Each sample is one complete independent two-path current. This idealization requires two such samples per direction, counting Nₕ directions with multiplicity. The normalized flat scalar uses 1/(2π√Nₕ) times the raw sum, so g²=4π²χ²/Nₕ. Agreement requires χ²P★=32. A unit gain gives only **5.10%** of the nominal strength. Matching the target by setting χ=4.42947 would fit the missing factor. Reusing a guide, splitting a fixed population between channels or changing its physical gain changes the inference.

The efficient experiment is to establish the **independent** distance response of the participating observers, with the separated and rotation controls. If its normalization follows from their records, the conditional theory predicts the [clock and bearing changes](annular_light.md) with no force fit. This requires deriving the common metric action and identifying its canonical tensor normalization in the law. A classical metric inferred only from mean readings need not supply any such quantum shear.

Run `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.shear_gain` from the repository root. The nominal census is a parameter comparison and the guide runs are independent prepared experiments.
