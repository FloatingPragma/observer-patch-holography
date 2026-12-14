# Two frequency ratios on the same annulus

**Each station could compare the spacing of two radial resonances with the spacing of two local ring resonances.** The difference of the ratios is independent of both stations’ clock scales. At a flat reference even independent changes of the two rim radii cancel to first order. The comparison measures one average of the optical geometry.

[Synthetic readings](optical_spacing.json) · [Calculation](optical_spacing.py) · [Independent controls](test_optical_spacing.py) · [Nested surveys](nested_rays.md) · [Temporal response](../row_26/response_action.md)

## 2a · What the receivers would record

Use the proposed placement of 291 at ℓ=1.5 and 288 at d=2.5 in [the inner comparison](../row_26/six_radii.md), with radius x measured in one length unit L. Level 4, release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. The six-holder experiment supplies a source comparison. The placement, resonators and null propagation below are hypotheses. There are no identified v4 resonance readings in this calculation.

Test a stationary radial path between the two receivers with a reflection at each end. At each rim also test a guided complete great circle at the fixed area radius. A guide is needed since a free null ray need not remain on that circle. Require the same isotropic nondispersive null speed on both paths, a single resolved propagation family and known boundary delays. For a total phase 2π f T + β = 2πj, two adjacent longitudinal modes differ in ordinary frequency by 1/T when β is independent of frequency. Use the radial **round trip** and a single complete circuit of each ring. Keep the same polarization and direction family on the ring. Resolve missed lines and aliases independently.

At station i read both spacings in the same local time unit, form rᵢ = radial spacing / ring spacing, then compare the records

    W = 1 − (r_d − r_ℓ)/π.

No epoch or rate is exchanged. A common local change of scale cancels exactly within each simultaneous comparison. A rate change between the two readings or unresolved drift across a measurement window requires its own correction.

## 2b · Which deformation the comparison detects

Write the static line element in units of L as −N² dt² + g² dx² + x² dΩ². Put ρ=x/N and D=∫ℓᵈ g dx/N. If the clock at i records cᵢ units per unit proper time, its spacings are

    f_radial,i = 1/(2 L cᵢ Nᵢ D),        f_ring,i = 1/(2π L cᵢ xᵢ).

Thus rᵢ=πρᵢ/D. The exact comparison is

    W = 1 − (ρ_d−ρ_ℓ)/D = ∫ℓᵈ (g−1+x ∂ₓ ln N) dx/N  / D.

At a flat reference the integrand vanishes. Even when the two radii vary independently between static preparations, their first-order endpoint terms vanish. With G=δg, φ=δ log N, m=xG and c=x²φ′ the slope is

    δW = ∫ℓᵈ (G+xφ′) dx/(d−ℓ) = ∫ℓᵈ (m+c) dx/x /(d−ℓ).

For the conditional inner profile m=c=4 per unit κ this gives **8 ln(5/3) ≈ 4.086605** per unit κ. At fixed radii the log slopes of rᵢ are 4/xᵢ−8 ln(5/3), about −1.419938 and −2.486605. A common clock recalibration cannot produce these changes. On the [fixed temporal operator](../row_26/response_action.md), changing a faithful stationary preparation preserves the exact frequency support. Interpreting fixed identified lines alone as the two combs would give zero slope. A change of relative line weights or of a finite fitted peak is insufficient. The physical paths and a source-dependent optical response must be established separately.

## Check against the nested records

No relation between mass and pressure is needed. Take the [nested measurements](nested_rays.md) B=δ log(V/R³) and mean log lapse variation n relative to each rim. Define F=B/3−n. The nested identities give (x³F)′=x(m+c). Integration by parts yields

    δW = [xF]ℓᵈ/(d−ℓ) + 2 mean(F).

The mean uses a uniformly chosen radius on the interval. Two endpoints and that mean suffice. With absolute errors ε_B and ε_n on each input including its mean, the error is at most 6(ε_B/3+ε_n) on this interval. Independent errors ε on each measured spacing ratio contribute at most 2ε/π to W per preparation. Estimating a slope from two preparations requires adding the two errors and dividing by the preparation separation, plus any finite-difference bias.

At fixed radii a second check uses the radial limit of the [echo and spacing calculation](nested_rays.md). For T the variation of the near-clock half echo in L units and Z the log arrival-spacing variation at the far clock, δW=(T+dZ)/(d−ℓ). With moving rims this latter expression needs a displacement correction.

| Synthetic first variation | From nested records | From radial echo and timing |
|---|---:|---:|
| m=c=4 | 4.086605 | 4.086605 |
| m=4, c=0 | 2.043302 | 2.043302 |
| m=0, c=4 | 2.043302 | 2.043302 |
| Changed lapse between the same three integer rims | 4.002068 | 4.002068 |

The tests also integrate the finite optical length with g=exp(tG) and N=exp(tφ), varying the two radii and both clock rates separately. The slopes agree within 10⁻⁹. The moving and fixed rims already give different W at t=.01, as expected beyond first order.

**Controls.** In a flat unit interval an unremoved round-trip service delay τ in the same units gives W=τ/(2+τ). Conversely a conformal change can be invisible even at full precision. In optical radius y take x=y exp(.02y²), N=exp(.02y²), g=1/(1+.04y²). Then g dx/N=dy and ρ=y. Holding the optical endpoints fixed preserves both ratios while the lapse ratio changes by over 8%. A single optical moment leaves the separate spatial profile, clock gradient, pressure, proper volume and gravitational strength undetermined.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_27
.venv/bin/python -B -m "$m.optical_spacing"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_optical_spacing" "$m.test_nested_rays"
~~~
