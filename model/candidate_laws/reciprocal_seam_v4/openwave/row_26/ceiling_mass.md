# What mass would the two entropy ceilings require?

**A static spherical interpretation would require ER > 3.382 × 10⁻⁸ on the selected comparison**, with proper energy E and areal radius R in units c = ℏ = 1. Neither a numerical value of G nor a flat reference enters this bound. It tests an interpretation of prepared field records. No static source, radius or gravitational strength has been measured here.

[Arithmetic](ceiling_mass.py) · [Bounds and controls](ceiling_mass.json) · [Checks](test_ceiling_mass.py) · [Two entropy ceilings](two_ceilings.md)

## 2a · Field readings

Use the [Level 3 experiment](two_ceilings.md) on the inherited free field, release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `3d219cfc680b34b9ac5a66d3b6e870b5d0a23f1e7370322791dee0dac3801135`. The prepared launch has two unread dipoles with mean zero and each second moment fixed at .001. At count two observer 124 estimates the excess raw flux square on face 7 with required total error ≤ 4 × 10⁻⁸. This selects either eight or thirteen faces and a Gaussian comparator. At launch on separate copies that comparator gains **more than 4.25 × 10⁻⁷ nats** on the selected register over the unknown reference.

Every individual face has the same excess energy in both launches. In the [local free action](crossing_action.md) the potential shift vanishes, so the first raw flux shift equals the initial one. The only excesses are .0005 each on faces 33, 40, 41 and 49. Disjoint dipoles remove every cross term from these squares. Their correlation still affects regional entropy. These comparisons do not identify a 3+1D stress tensor.

## 2b · A test in the observers' agreed geometry

Call the selected comparator B and the original reference A. Suppose both potential comparisons are admissible on their respective **matched proper volumes**, with the full regional entropy identified and a common positive area calibration η. Require reference saturation on both and the [finite ceiling](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L1001-L1012) on the respective comparators. With d = 4.25 × 10⁻⁷ minus any extra slack, excess or measurement allowance, require d > 0. In the selected region

    d < η 4π(R_A² − R²),     R = R_B.

This finite step needs no second equilibrium. For the mass inference assume each preparation admits one regular static spherical reconstruction on the measured domain. Use proper radial distance ℓ, increasing circumference radius r and y = dr/dℓ > 0. Require the [rest equation](../row_27/exterior.md#predict-the-boundary-from-the-source) throughout, zero cosmological term, G = 1/(4η) and complete nonnegative density ρ including supports. Thus

    y² = 1 − 2Gm(r)/r,    dm = 4πr²ρ dr,    m(0) = 0.

These assumptions include the response of a stationary source. The actual free pulses evolve. Neither an entropy maximum nor a single launch snapshot establishes that response. Averaging records on separate geometries would need its own justification.

### The strength cancels in the source bound

In B put x=r/R, U=1/y, M=m(R), E=∫ρ dV=∫U dm and I=∫₀¹3x²U dx. The matched volume is 4πR³I/3. Since y_A≤1 it is at least 4πR_A³/3. Therefore

    d < πR²/G (I^(2/3) − 1) ≤ 2πR²/(3G) (I − 1).

Use [the proper-energy identity](echo_energy.md#eliminate-the-unknown-radius), obtained by integrating U times the derivative of x(1−y²)/2,

    J = GE/R = 1−y(1) + ½∫₀¹ (U−1)²/U dx.

Split U−1 = (U−1)²/U + 1−y. The first term contributes at most 6[J−1+y(1)] to I−1. The second contributes at most 3GM/R ≤ 3[1−y(1)] since 1−y ≤ 1−y² ≤ 2GM/(Rx). Hence I−1 ≤ 6J and **d < 4π R E**. This needs no lower calibration of the radial slope.

For a supplied bound y≥b>0 throughout B, use U−1 = 2Gm(r)/[r y(1+y)] directly. Then I−1 ≤ 3GM/[R b(1+b)] and **MR > b(1+b)d/(2π)**. At b=.99 this exceeds 1.3325 × 10⁻⁷ with no extra slack. M is the active mass in the exterior integral.

### Which common source would fail?

Subtract the volumes at the same r=R. In A, d(area)/dV = 2y_A/r ≤ 2/R between R and R_A. The volume of that shell equals the difference of the B and A volumes through R. Rationalizing U_B−U_A gives

    d < (4π/R) ∫₀ᴿ r [m_B(r)−m_A(r)] / [y_A y_B (y_A+y_B)] dr.

Some enclosed mass must increase. If both y≥b then R sup(m_B−m_A) > b³d/π, exceeding 1.3126 × 10⁻⁷ for b=.99 at zero extra slack. Thus assigning the unchanged face energies to identical cumulative masses at every fixed areal radius fails. Different radial assignments, stress from other records or changing supports remain possible. Equal total masses are allowed.

### What would a released observer record?

Nonnegative density and E>0 force M>0. Add a smoothly matched static vacuum exterior satisfying both rest and radial balances, no surface layer, and [the geodesic comparison](directions.md#what-reaches-the-released-body). Release probes from static stations at R and 2R. At release each uses its own proper clock τ and the common circumference survey. The initial inward **areal-radius** acceleration j = −d²r/dτ² obeys

    j(R) = 4j(2R) = GM/R² > 0.

A static station's local distance acceleration has a different factor. For tagged light emitted at R and received at 2R on the [same exterior](../row_27/exterior.md#the-records), the received to emitted proper interval ratio Q satisfies R j(2R) = (Q²−1)/[4(2Q²−1)]. These exact predictions require the common propagation assumptions. The unknown absolute G, radius, source identification and finite directional errors still matter for a strength test. No difference between the two exterior masses follows from an interior difference alone.

## Why the density sign matters

For mathematical controls take G=R=1 and a flat matched reference of radius k=1.0000001. Put U=1+a x² with a=5(k³−1)/3, or U=1+c x²(1−x²)² with c=105(k³−1)/8. Both give I=k³ and η times the same area loss π(k²−1)>d. Each can use a lapse normalized at the rim with log N = (U(1)²−1)(x²−1)/4 to match its exterior derivative.

The first mass increases outwards and gives j(R)≈5 × 10⁻⁷. The second is positive inside but falls back to zero, requiring negative density somewhere. Its exterior is flat. These controls test the geometric implication alone.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$p.ceiling_mass"
.venv/bin/python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$p.test_ceiling_mass" "$p.test_two_ceilings"
~~~
