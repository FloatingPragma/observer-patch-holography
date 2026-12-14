# Can two observers measure curvature without knowing their separation?

**Two fractions suffice under a common constant-curvature spatial interpretation.** One measures the shared part of two equal balls. The other measures which part of the first boundary lies inside the second. Together they determine the ball's angular radius and the centres' separation in units of the ball's proper radius. The Level 4 colour experiments supply two hypotheses to test. Neither fraction has been measured there.

[Predictions](lens_ruler.json) · [Calculation](lens_ruler.py) · [Independent shell integral and rational bounds](test_lens_ruler.py)

## 2a · What the observers could compare

Use the [registered Level 4 path](shared_relays.md) 291–290–481–483–480, release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. The [tag readings](live_prompt.md) give a fractional increase a ≈ .15042149 from the shared reference to the full uniform comparison. The endpoint frequency budget gives .147 < a < .154. The [repeat measurement](live_source.md) supplies a separate proposed energy change.

For a new survey identify 481 and 290 as distinct centres. Give each a stationary boundary and a membership test on the same static rest slice. Compare identified survey markers, including negative answers, in both directions.

* **Volume fraction F.** Sample equal proper volumes throughout the first region. Ask how often the second centre includes the same marker. A calibrated density of passive markers or independently surveyed cell volumes could supply the weights.
* **Rim fraction J.** Starting at the first centre sample uniform local solid angles. Follow each **spatial geodesic** to the first boundary. Ask what fraction of these endpoints the second centre includes. In the spherical model this is also the fraction of the first boundary's area inside the second.

Verify marker correspondence, static placement, selection, missed detections and any effect of the probes. A colour contact need not represent an equal proper volume. Using light bearings for the spatial survey requires a separate calibration of the rays. No synchronized clock zero is needed.

## 2b · The spatial calculation

Require equal geodesic balls of proper radius L in a common ordinary patch of a three-sphere, with no quotient identifications or cut points. Allow the flat limit. Let b be L divided by curvature radius, 0 ≤ b ≤ .95. Let x be the centre separation divided by L, 0 ≤ x ≤ 2. Put h=bx/2 and B=b−sin b cos b. Then

    F(b,x) = 1 − (h−cos²b tan h)/B,
    F(0,x) = 1 − 3x/4 + x³/16.

On the unit three-sphere project onto the two-plane of the centres. Uniform volume projects to uniform area on the unit disk. Indeed the two orthogonal plane radii are r and √(1−r²), giving volume element r dr dφ dψ. Place the centres at angles ±h. The joint test requires r cos(h+|φ|) ≥ cos b, so |φ| ≤ b−h. Integrating the two symmetric halves gives ∫ₕᵇ (1−cos²b sec²v) dv. One ball gives B. Expansion at zero gives the flat expression.

At fixed b the fraction decreases with x. At fixed 0 < x < 2 it **increases** with b. To see this, substitute v=bu and expand sec²b−sec²(bu) as an integral of its derivative. Swapping integrals gives F as the mean of max(0,1−x/(2u)) under density proportional to

    u sec²(bu) tan(bu),     0 < u < 1.

The log derivative of this weight with respect to log b is 2v tan v + 2v/sin(2v). It increases strictly with u since sin t − t cos t has positive derivative on (0,π). Its covariance with the increasing test function is positive. Thus for .8 ≤ x ≤ 1.6,

    .056 = F(0,1.6) ≤ F(b,x) ≤ F(.95,.8) < .486513 < .487.

### Drop the separation calibration

For 0 < x < 2 the spherical cosine law on the first rim gives the clipping half-angle θ about the direction toward the second centre,

    c = cos θ = cot b tan h = 1−2J.

At b=0 use c=x/2. At **fixed J** the ordering reverses. Now 1−F is

    [atan(c tan b) − c sin b cos b] / B.

Both terms of this quotient vanish at zero. The numerator's derivative divided by B′ is

    c [1 + (1−c²)/(2(1−(1−c²)sin² b))].

This is strictly increasing in b, so its average weighted by B′ up to b increases too. Thus F strictly decreases with b. An admitted pair F,J fixes b uniquely and then x. Either fraction alone permits a change of placement. Coincident and disjoint regions do not give this inversion.

## Two full-strength predictions at zero offset

Use the same proper volume as a flat reference of radius R★. Write K for spatial sectional curvature times R★². Then 3B/2 = K^(3/2) and the area ratio is sin²b/K. The [reciprocal prescription](overlapping_balls.md) sets K=(1+a) sin²b at full strength, dropping linearity across source strengths. The [linear curvature control](volume_control.md) sets K=5a from the reference slope. In each case b grows with a. For the reciprocal rule, 3B/(2sin³b) is the mean of (1−u²sin²b)^(−1/2) under 3u² du on [0,1].

First take x=1 as a boundary calibration, with each centre on the other's rim. This is the limit of the strict interior placement. J=1/[2(1+cos b)].

| Calibration | Nominal area ratio | Nominal F | Allowed F | Allowed J | Allowed θ |
|---|---:|---:|---:|---:|---:|
| Reciprocal | .869247 | .353524 | .35261–.35447 | .29638–.29862 | 65.96°–66.25° |
| Linear curvature | .838394 | .364627 | .36316–.36618 | .30918–.31289 | 67.56°–68.03° |

Total absolute error at most .0043 in F, .0052 in J or .65° in θ suffices separately. Include placement error. For F, |∂F/∂x| ≤ b sin²b/(2B) ≤ 3/4 by concavity of sine in B=2∫₀ᵇsin²v dv.

**Strict interior example with unknown x.** If the survey returned J=.320±.001, both hypotheses would place each centre inside the other ball. The reciprocal would require F in .40760–.41680 and linear curvature .38242–.39452. The intervals use monotonicity at fixed J, and F increases with J at fixed b. Absolute error at most .0065 in F would separate them. This hypothetical outcome illustrates a test independent of the contrast used to make the predictions. Neither the common spatial interpretation nor an absolute gravity scale follows from the colour records.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$p.lens_ruler"
.venv/bin/python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$p.test_lens_ruler"
~~~
