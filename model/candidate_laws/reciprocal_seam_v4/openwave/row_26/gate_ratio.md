# One interval ratio and a single entropy sign

**Local clock units can drop out of the gravitational test.** A home records whether a return beats a deadline set by two arriving tags. The source predicts how often it should succeed. If the prediction holds across the stationary band, one inner radar bound, one shell volume bound and the entropy sign on **rest** balls suffice to prove the predicted inverse-square response. This route does not require moving local balls.

[Targets](gate_ratio.json) · [Calculation](gate_ratio.py) · [Controls](test_gate_ratio.py) · [Weighted comparison](ConeSign.lean) · [Optical uniqueness](ConeRatio.lean) · [Alternative using both calibrated readings](shell_cone.md)

## What the observers compare

Use [the same clocks, pulse and geometry](shell_cone.md#2a--what-each-observer-records). Anchor Middle at areal radius \(w=3/8\). Inner and Outer have fixed areal radii \(u=1/4,v=1/2\). D independently weighs the source. Set \(T=E/(4\eta)\) before any optical comparison, with a separate [area calibration](shell_scale.md). The reference has \(h=1-r^2,\ q=\sqrt h,\ C=1/(rh)\) in unit horizon coordinates.

Middle transmits two tags a known proper interval apart. At a fixed signed radar address the home uses the interval between the **received** tags. On a uniform trial it asks whether the corrected half return from a respondent on its own rim takes at most a fraction λ of that interval. Retain failures and control loss, coverage and service delays. The [fair two-angle choice](shell_cone.md#a-minimal-control-for-changing-respondent-weights) cancels one known selection effect.

The yes probability divided by \(\lambda^2\) as λ tends to zero is the squared received interval divided by \(4R^2\). Its fractional first change is
\[
 L=e+2b=2(n+J/r).
\]
Here e,b are the two fixed-address responses, n the change in log lapse and J the change in signed radar range at fixed areal radius. All symbols denote first variations where indicated. A common multiplicative clock factor cancels even when it differs between preparations, provided it is the same during the two local intervals. Middle still needs its unit, and every user needs calibrated delays and short-time resolution. A [fixed finite array](rim_resolution.md) alone does not yield this limit.

Put \(\Delta x=\operatorname{atanh}r-\operatorname{atanh}w\). The target, denoted by a star, is
\[
 L_*(r)={2T\over r}\left[2\log{r q_w\over w q_r}
       -C(w)(\Delta x-r+w)\right],\qquad
 J_*(r)=r\{L_*(r)/2-T[C(w)-C(r)]\}.
\]
It follows by integrating the radial light equation with \(m=T,\ n_*=T[C(w)-C(r)]\). It is a prediction for the release and spatial profile together. Per unit T, the **inner limit is −6.840564** and the **outer limit +2.472660**. The signs alone already distinguish that optical change from merely adjusting local clock gains. Measure the profile on the open band, using continuity at the rims.

## Which premises suffice?

1. Establish \(L=L_*\) throughout the band and \(J(u)\le J_*(u)\). Since the inner address is negative, Middle's ordinary half-trip change to Inner must be **at least** \(.56416144\,q_w T\) to the quoted accuracy. Use the formula for exact comparisons.
2. For the proper shell with the same two fixed areal ends, establish \(\delta V/(4\pi)\le T(1/q_v-1/q_u)\). Equality follows from the [difference of the two enclosing fixed-volume balances](shell_readout.md). Only the indicated inequality is needed.
3. Establish \(m'\ge0\) where \(m=-r\,\delta F/2\). The [OPH small-ball comparison](three_rims.md#2b--the-implication) gives this sign from a nonpositive right variation of matter entropy plus η times the whole area at fixed proper volume, on local rest balls with vanishing leading matter term. Use its subtraction, common stress and remainder bounds. The [local scalar result](collar_area.md) supplies the matter part on the conditional pulse. The proper area term remains an independent premise.

To prove sufficiency write \(\mu=m-T,\ K=J-J_*,\ p=1/(r^2q^3)\). The [radial clock equations](shell_cone.md) give
\[
 (qK/r)'=p\mu-(L-L_*)/(2rq).
\]
Since K(w)=0, the first test gives \(\int_u^w p\mu\ge0\). The second gives \(\int_u^v r^3p\mu\le0\). The third makes μ nondecreasing. Hence \(\mu(w)\ge0\) and the outer part of the first integral is also nonnegative. Increasing the weight by the strictly increasing factor \(r^3\) increases the normalized mean strictly unless μ is constant. This follows by integrating \((r^3-s^3)(\mu(r)-\mu(s))p(r)p(s)\) over both radii. Thus \(\mu=0\). The first integral can alternatively be bounded by [one bearing integral](spatial_band.md) on the inner band.

Now \(K=0\) and \(n=n_*\). The [release identity](ConeRatio.lean) gives \(D=r^2(2m/h+h n')=T\), so the additional proper acceleration is \(-T/r^2\). The [oblique return](../row_27/cone_ray.md) becomes a held prediction. The inference uses the common spherical metric for light, clocks and released bodies. It assumes no exterior Einstein equation.

## Why keep the inner comparison?

Choose \(\mu=r-c\), with c the mean radius weighted by \(r^3p\). This passes the shell and monotonicity tests. Set \(K=(r/q)\int_w^r p\mu\), \(n=n_*-K/r\). The entire optical test passes, yet the signed inner range J exceeds the target by .036051, so Middle's proper half-trip falls short by \(.036051\,q_w\). The release strength differs at Middle by .017279. This control is a variation of a supplied metric.

For errors, normalize the inner and shell weights to probability measures with cumulative functions F and G. Write \(P=\int_u^w p\), \(Q=\int_u^v r^3p\). The difference of their means of μ is \(\int(F-G)m'\,dr\) with the shell mean first. The gap rises then falls since the density ratio is proportional to \(r^3\) before w and F is constant afterwards. On [.3125,.4375] it exceeds .349. Thus if the normalized shell excess is at most b₀, K(u) at most j and the absolute error in L at most ε, all tolerances nonnegative,
\[
 m(.4375)-m(.3125)\le(b_0+2.504j+.138\epsilon)/.349 .
\]
The two multipliers bound \(q_u/(uP)\) and \(\int_u^w dr/(2rqP)\). This controls spatial variation. Pointwise acceleration can still be sensitive to rapid changes in the lapse.

**Present evidence.** The [24-holder guide](../row_27/middle_guide.md) returns an unchanged two-write spacing at the first hits on its tested input code. That insert has no surveyed round rim. The thermal pulse and the [nine-holder angular result](angular_caps.md) are distinct preparations. No measured L profile on the weighed v4 source is claimed. Without it and the independent geometry and strength premises this implication leaves the gravity rows open.

Run `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.gate_ratio` at the repository root.
