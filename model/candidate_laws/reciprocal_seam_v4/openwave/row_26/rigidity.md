# Which stations do two exact survey totals fix?

**2b Consensus spacetime.** Given independent source strength and two signs, matching the two totals fixes the radial slopes and relative clock rates at every station sampled by both surveys. These are conditional comparisons in the geometry observers reconstruct together. The [smooth survey and its error bounds](one_echo.md) need additional premises between stations. No v4 archive supplies these surveys.

[Lean proof](rigidity.lean) · [Exact rational controls](test_rigidity.py)

## Two positive sums

Use finitely many distinct area radii xᵢ = rᵢ/R ≥ 1 including a rim o at xₒ=1. Set c=1 and supply 0 < u = GM/R < 1/2 from the source independently of the survey. Let yᵢ = dr/dℓ > 0 use proper radial distance and let Nᵢ > 0 give static clock rates relative to the rim. Assume

    mᵢ = xᵢ (1−yᵢ²)/2 ≥ u,     Dᵢ = log(Nᵢ yₒ/yᵢ) ≥ 0.

Take fixed positive weights aᵢ and bᵢ at every sampled station. With vᵢ = √(1−2u/xᵢ) require

    Σ aᵢ/yᵢ = Σ aᵢ/vᵢ,
    Σ bᵢ exp(−Dᵢ)/yᵢ² = Σ bᵢ/vᵢ².

These are weighted local radial and optical comparisons. The second uses the radial flight time density in rim units divided by yₒ. Its denominator in the proof is yᵢ Nᵢ yₒ. Counting a single integrated echo as this sum would need an independent quadrature argument.

The first sign gives yᵢ ≤ vᵢ, so equality of sums forces equality term by term. The second sign now orders all optical terms in the other direction. Thus Nᵢ = yᵢ/yₒ. The Lean theorem `surveys` needs only the two signs at the sampled stations. It uses a positive reference root at each radius.

## Independent comparisons

Write f=y². For xᵢ < xⱼ, theorem `endpoint` gives

    (fⱼ−fᵢ) / [2(xⱼ−xᵢ)] = fₒ (Nⱼ²−Nᵢ²) / [2(xⱼ−xᵢ)]
                            = u/(xᵢ xⱼ) > 0.

The right side is the uniform interval mean of u/x². Turning either divided difference into the actual mean of the released probe's inward acceleration times R requires the [geodesic and intervening lapse conditions](one_echo.md). On the same static geometry two repeated pulses along one direct outward null ray with unchanged delay give received over emitted proper interval Z = Nⱼ/Nᵢ = vⱼ/vᵢ. The [terminal sine](../row_27/exterior.md#why-a-local-bearing-alone-misses-part-of-the-effect) is the launch sine times Z xᵢ/xⱼ. These predictions require independent clocks and angle measurements for a test. The integrated bend is still undetermined by endpoint samples.

The synthetic controls use u=.00995, three exact rational radial slopes and equal weights. Dropping either sign lets two stations cancel errors in both totals. Even keeping both sampled signs, subtracting a small positive bump from f between two stations and taking N=y/yₒ leaves every sampled value unchanged while one intermediate release points outward.

~~~sh
p=model/candidate_laws/reciprocal_seam_v4/openwave/row_26
(cd Lean && ELAN_NO_NET=1 lake env lean "../$p/rigidity.lean")
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider "$p/test_rigidity.py"
~~~
