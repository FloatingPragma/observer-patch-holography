# Weighing a source from the volumes observers agree on

**Two finite volume comparisons can determine a static gravitational mass length without observing the pull.** The observers first survey how light travels through a surrounding region. They compare the proper volumes of two parts of that same region. A common multiplicative error in both proper volumes cancels. This implication requires a static vacuum region with two constant clock-rate boundaries, a common optical survey in three dimensions and the vacuum lapse equation. The seven Level 202 histories constrain the clock comparison. They have no such volume survey yet.

[Finite flux proof](volume_mass.lean) · [Inversion](volume_mass.py) · [Record and calibration examples](volume_mass.json) · [Independent tests](test_volume_mass.py) · [Clock and path comparison](path_clock.md) · [Exterior predictions](../row_27/exterior.md)

## The comparison

Call the inner receiver C. Clocks, radar and angles on overlapping regions must reconstruct the same optical lengths after conversion to C's units. In a static description put

    ds² = N²(−dt² + h),     N(C) = 1.

Here h is the optical spatial metric, t measures C's proper time, and c = 1. In this paragraph h is a metric, distinct from the compactness parameter of the exterior test. A stationary receiver measures N dt. Identified light signals determine optical times. A local proper volume measured independently on the corresponding static slice has density J = dV_proper/dV_optical = N³. Hence F = J^(2/3) = N². This is a local relation. Taking the power of a finite region's average J generally gives a biased estimate of the average F.

For a stationary receiver B with constant clock rates in the [seven-history comparison](../row_27/threshold_clock.md), let q be the B-to-C ratio of proper durations per record. If the observed optical timing ratio is α, then N(B) = q/α. Granting q = 1 gives the necessary open intervals, rounded outwards,

    .99980440 < F(B) < 1.00019564,      .99970662 < J(B) < 1.00029346.

The [common coordinate](../row_27/common_time.md) uses one local Planck time per commitment under c6. In the proper-time reading this sets q = 1 by declaration. The [two-receiver replay](../row_27/clock_window.md) uses the matched initial reports alone and gives weaker bounds. A count of how many reports arrived supplies neither J nor an independent q. Changing the lapse between the seven clocks can preserve all their tick comparisons and [many entire volume comparisons](volume_glue.md). This motivates specifying exactly which volumes to compare.

## Why just two regions can suffice

Take a connected, compact optical annulus with an inner surface surrounding the source and an outer surface. Assume F is one on the inner surface, constant on the outer surface, and harmonic in between. These assumptions can be tested separately. Determine from the independent optical survey the harmonic function U that equals zero inside at the inner boundary and one at the outer boundary. Its Dirichlet energy is

    K = ∫ |grad U|² dV_optical = ∫outer ∂ₙU dA_optical > 0.

Uniqueness gives F = 1 + b U, b > −1. Use the inner band U ≤ 1/4 and outer band U ≥ 3/4. On each compare the same region's proper and optical volumes. The ratio of these two readings, outer over inner, must be

    W(b) = mean_outer (1+bU)^(3/2) / mean_inner (1+bU)^(3/2),

where both means use the surveyed optical volumes. The derivative of log W is the difference of two positively weighted means of 3U/[2(1+bU)]. That function strictly increases in U. The separated bands make the derivative strictly positive. Thus the measured ratio fixes b uniquely if a solution exists. W above one selects positive b. Invert the two ends of a measurement interval, allowing for band placement and optical errors as well. For exact U, the difference between this function at 3/4 and 1/4 bounds the derivative below.

Even if the optical weight distribution within each band is uncertain, let x = W^(2/3). Taking the extreme values of U in each band brackets x between 1+b and (1+3b/4)/(1+b/4), in either order. Near unity this brackets b between x−1 and 4(x−1)/(3−x). The round calibration below, including ±.0001 in W, gives .003755 < b < .007794 by this weaker method. Its blank gives |b| < .000134. The bands must still be identified independently.

The clock at the outer boundary should then run at √(1+b) relative to C. A third band or an independent clock is a check. The gravitational length referred to C is

    μ_C = (1/8π) ∫outer ∂ₙF dA_optical = K b/(8π).

This method does not require spherical symmetry. It does require the exterior assumptions. If a boundary is not a surface of constant rate, the same two volume totals need not suffice.

## Physical meaning of the flux

Write γ = N² h for the proper spatial metric and n for the stationary unit time direction. In a static metric the nonzero time connections are Γ⁰₀ᵢ = ∂ᵢ log N and Γⁱ₀₀ = N γⁱʲ∂ⱼN, with lower-index symmetry. Contraction gives Ric(n,n) = Δ_γ N/N. Using the volume and inverse metric in the divergence,

    Δ_h F = 2 N⁴ Ric(n,n),       ∂ₙₕF dA_h = 2 ∂ₙγN dA_γ,

where the two boundary normals point outwards. This gives the static vacuum harmonic equation when Ric(n,n) = 0. Under the [Einstein comparison](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L1159-L1198), Ric(n,n) = 4πG_N(ρ + tr p) − Λ. Integrating through a regular static interior gives

    μ_C = G_N ∫ N (ρ + tr p) dV_proper − (Λ/4π) ∫ N dV_proper.

Include supports, binding, stresses and any flux through an excised inner boundary. This is the static Komar mass length normalized to C. An isolated rest mass additionally needs a rest frame, exterior clock normalization, the same enclosed source with a blank and an independently calibrated gravitational coupling. The exterior equation can be tested as an effective description or deduced from the matched regional estimates. Assuming it for this inversion cannot count as demonstrating its origin on v4.

For a nonuniform boundary Green's identity gives 8πμ_C = ∫both F ∂ₙU dA_h + ∫annulus U Δ_hF dV_h, with outward normals of the annulus. Since 0 ≤ U ≤ 1 and the outer and inner normal weights integrate to K and −K with the corresponding signs, absolute errors εₒ, εᵢ in boundary F cost at most K(εₒ+εᵢ) plus ∫|Δ_hF| before dividing by 8π. A quantitative use of the two-band inversion also needs bounds on departures from F = 1+bU inside the bands.

## Exact finite comparison

Use optical conductances measured independently, symmetric wᵢⱼ, L fᵢ = Σ wᵢⱼ(fᵢ−fⱼ). This L has the sign of the negative differential Laplacian. With boundary values zero and one for U,

    Σouter L F = Σboundary F L U + Σinterior (F L U − U L F).

The [Lean proof](volume_mass.lean) checks reciprocity, the identity, its harmonic specialization and the residual bound. The six-site instrument control has K = 29/19. The two outer rates squared receive weights 16/29 and 13/29. The boundary predicts flux 8/95. A change at one interior site leaves those readings fixed and changes the flux to 21/475, with exactly 1/25 accounted for by the interior residual. These are calibration controls. Neither raw contact counts nor a plot of receipt shells has been identified with the optical conductances.

## Round calibration and held comparison

Take the same illustrative static exterior as in the [clock and bearing test](../row_27/exterior.md). Set the inner areal radius R = 1, outer radius 2R and f = 1−2m/r with 2m/R = .01. Normalize C's clock with a = √f(R). In the optical metric radial lengths are a dr/f and areas are 4πa²r²/f. Thus U = 2(1−R/r), K = 8πaR and μ_C = m/a. Independent integration of the proper volumes with weight 4πr²/√f gives

| Band | Proper volume | Optical volume |
|---|---:|---:|
| Inner | 2.073550 | 2.071414 |
| Outer | 16.398465 | 16.288100 |

The ratio is 1.00573903. Inversion using the optical weights yields μ_C = .00502519 and clock ratio 1.00252207. At ±.0001 on W alone the mass interval [.0049376,.0051128] is separated from the flat control [−.0000881,.0000881]. Restoring the exterior clock convention recovers m = .005. The accompanying optical survey is supplied by the calibration geometry. This example checks the inverse. It is incompatible with the equal-entry seven-clock bound if C and B are identified with those two boundaries. Such an identification has no support in the records.

## What the v4 experiment would need

Use the very same named observers for the optical survey and the two proper-volume comparisons. Identify common events by the records they exchange. Measure the band volumes using an independent volume calibration or prove a counting rule on these regions. Keep a held clock and an oblique ray out of the inference. Check the source integral with independently measured stress and calibrated η so that G_N = 1/(4η) is fixed before reading any pull. The [reduced directional comparison](directions.md) and [exterior propagation](../row_27/exterior.md) specify the remaining route to the two rows.

~~~sh
p=model/candidate_laws/reciprocal_seam_v4/openwave/row_26
.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.volume_mass
.venv/bin/python -B -m pytest -q -o consider_namespace_packages=true "$p/test_volume_mass.py"
(cd Lean && lake env lean -DwarningAsError=true "../$p/volume_mass.lean")
~~~
