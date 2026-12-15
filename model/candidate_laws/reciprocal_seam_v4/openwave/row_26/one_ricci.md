# A short route from two measured averages to the inverse square

**In a stationary spherical band around the supplied de Sitter reference, two matching averages and one sign condition suffice.** The sign concerns a single component of curvature throughout the band. It can follow from two OPH area comparisons or from one direction of causal intervals at each radius. Reconstructing ten components is unnecessary on this domain.

[Five finite proofs](OneRicci.lean) · [Independent calculation from the metric](test_one_ricci.py) · [Causal counts with varying density](five_centres.md) · [Mean from light](angular_release.md) · [Mean from clocks and events](release_count.md)

## What to establish on v4

1. **Weigh the same source independently.** D obtains E from the prepared [scalar pulse](compact_current.md). Five stations can check it on their [earlier records](incoming.md). Establish their physical clock, radius and field calibration and determine G independently of any pull. The [boundary route](shell_scale.md) would give G=1/(4η) if the area identification and the transfer to changing geometries hold.
2. **Establish one nonzero inward response.** Use either the [observed track and incidence](angular_release.md) or the [two proper spacings and event count](release_count.md) to obtain mean inward change Aᵤᵥ for releases over [u,v]. Both methods require a common geometry, known areal radii and the identification of freely released probes with its timelike geodesics. With no fitting, test uv Aᵤᵥ=GE.
3. **Extend the result.** If the contraction K below vanishes throughout the band, step 2 on one subinterval fixes the whole profile. If only a uniform sign of K can be proved, test the second mean at double the radii. Agreement forces the same pointwise answer. The second band is a held prediction in the zero case.

The [two bands](release_count.md#double-both-radii) are [.20,.25] and [.40,.50] in horizon units. The same observation window and source must serve both. A nonzero signal in the incoming field alone fails step 2. Even exact de Sitter geometry without a response gives K=0 and both A zero.

## Why one curvature component suffices

Keep spherical symmetry and stationarity in the comparison region, with areal coordinate r and line element −N²dT²+dr²/F+r²dΩ². The reference has F=N²=q²=1−r². All δ readings are drive derivatives about it, in matched local orthonormal frames with signature (−+++). Define

    D_full = r² F ∂ᵣ log N,      D = δD_full = −r² δa,

where a is the initial second derivative of areal radius on the released probe's own proper clock. For the unit stationary and outward directions n,e, direct calculation gives

    D_full′ = r² Ric(n,n) − D_full ∂ᵣ log(N/√F),
    2F ∂ᵣ log(N/√F) = r [Ric(n,n)+Ric(e,e)].

At the blank D_full=−r³ and the logarithmic derivative is zero. Mixed static-radial terms vanish. Differentiating gives the key identity

    D′(r) = r² K(r),      K=δRic(U,U),
    U = √(1+B) n + √B e,      B=r²/[2(1−r²)].

The radial speed is r/√(2−r²). The [symbolic check](test_one_ricci.py) derives both equations from the connection without imposing an exterior field equation. A stationary reading along n alone can change sign even at constant D.

If K has one weak sign everywhere, D is monotone. Each observed uv Aᵤᵥ is the mean of D with strictly positive weight r⁻², since ∫ᵤᵛ r⁻² dr=(v−u)/(uv). For increasing D the first mean is at most D(.25), and the second is at least D(.40). Equality therefore forces a constant on the gap. A continuous function everywhere at or below its positive-weight mean must equal the mean, and likewise from above. This covers the two bands including their endpoints. The decreasing case reverses the inequalities. Consequently

    −δa(r)=GE/r²       throughout [.20,.50].

[Lean](OneRicci.lean) checks the contraction algebra, sign implication, gap bounds and extension to the closed interval. With errors, only the gap is guaranteed to lie between the enlarged mean bounds. A [smooth intervening change](test_one_ricci.py) preserves both means and defeats the pointwise answer when the sign condition is dropped.

## Two ways to obtain K

**Holography.** In the same tetrad write the variation of the Einstein tensor with the common vacuum subtraction as diag(e₀,p,t,t). Trace reversal gives

    K = a₀(e₀+p)+t = δG(V,V)−2δG(n,n),
    a₀=1/(2q²),         V=(√(2+a₀),√a₀,1,0).

Here δG denotes the tensor variation, distinct from Newton's constant. Use two fixed-volume small balls in those directions at each point. On an open empty region the effective scalar stress derivative vanishes. With the same subtraction, [OPH's regional residual identity and bound](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/QuantitativeSmallBall.lean#L126-L160) transfer the calibrated entropy, area and stationarity premises to the two contractions. Zero residuals give K=0. Errors εᵥ and εₙ cost at most εᵥ+2εₙ. A signed bound on the combination can suffice. The unknown vacuum trace cannot be dropped. A surface capacity bound by itself does not supply the stationary response.

**Causal intervals.** A geodesic clock crossing the event with four-velocity W compares a short interval of duration h and smaller copies. The [small-diamond expansion](https://arxiv.org/pdf/hep-th/0703098#page=7) gives the h² coefficient in the normalized four-volume as (6 Ric(W,W)−Scal)/180. In the static spherical tetrad choose

    b=1/6+5B/3,   c=1/3,   W=(√(1+b+c),√b,√c,0).

Then 6 Ric(W,W)−Scal=10 Ric(U,U) including the trace. This follows by expanding a diagonal tensor with two equal transverse entries. The [shifted comparison](five_centres.md) gives the coefficient even with smoothly varying marker density. One direction means one prescribed local orientation per radius. The sign throughout an interval requires a theorem or controlled coverage, and the short-duration limit requires a calibrated refinement.

**Status.** This is a conditional reduction of OW-26. The calibrated geometric response, identification of the source on the same physical records, uniform sign and unfitted strength are all open on v4. Nothing here assigns a mass to a catalogue entry.
