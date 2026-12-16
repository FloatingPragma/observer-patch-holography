# Two checks per curvature component

**The registered survey includes six independent curvature directions and a second test of every sign.** In a calibrated geodesic survey the first three perpendicular planes would already predict the leading area change at fixed volume. The present flat calculation supplies the blank only.

[Inputs and area ambiguity](screen_area.md) · [Replay](screen_curvature.py) · [Receipt](screen_curvature.json) · [Tests](test_screen_curvature.py) · [Lean proof of motion cancellation and chord coefficients](ScreenCurvature.lean) · [Gravity premises](../GRAVITY.md)

## 2b · Which chords exist?

At Level 202 home 1597151106 identifies the following offsets from signed arrivals, routes and the port bank. Home 1597151118 compares squared ranges D decoded from the calculated scalar ratios in the same registration, appointments and units as [the area test](screen_area.md). The receipt pins the common manifest. Use just the first five reference columns, O,X,Y,Z,W, at reports 0,2388,1631,977,5385. Relative to O their four nonzero vectors are

    X=(−√3,0,0), Y=(0,−1,0), Z=(0,0,1), W=(−2√3,−2,−3).

| Pair x,y | XY | XZ | XW | YZ | YW | ZW |
|---|---:|---:|---:|---:|---:|---:|
| p=x+y | 2631 | 1642 | 7474 | 972 | 7476 | 3749 |
| h=−(x+y)/2 | 12 | 74 | 103 | 6 | 883 | 42 |

Every chord below has a reference end. No p-to-h comparison or interpolated distance is used.

    L = DOx+DOy−DOp−Dxy+Dxp+Dyp
    J = 4(DOx+DOy+2DOh)−Dxy−2(Dxh+Dyh).

In Euclidean space, with O as origin, these equal |x+y−p|² and |x+y+2h|². Both vanish on the signed data. On rounded scalar ratios the largest absolute residuals are below 3 and 6 times 10⁻¹⁰ respectively. These are numerical checks, without a measured source perturbation or laboratory precision claim.

## What would close the leading area comparison?

Require the same convex physical rest section, matched events, a calibrated flat blank with these offsets scaled by r, and true spatial geodesic squares on repeated source trials. Use a smooth dial derivative δ at the blank. In normal coordinates the [distance expansion and small-ball area law](tetra_ranges.md) give a contribution −r⁴k(x,y)/3 to δDxy, where

    k(x,y) = (x×y)ᵀ K (x×y),    K = (δScal/2)I − δRic.

This sign gives positive sectional curvature on a sphere. The Euclidean terms in both contrasts have zero derivative for **arbitrary differentiable motion** of the registered stations. The remaining terms use k(x,p)=k(y,p)=k(x,y) and k(x,h)=k(y,h)=k(x,y)/4. Thus

    δL = −r⁴ k/3 + O(r⁵),      δJ = 2r⁴ k/3 + O(r⁵).

The second comparison tests the first. Neither requires a measurement of the changed station angles. For a curved blank one must also account for the background curvature contracted with the changed directions and lengths.

Remove the common diagonal factor diag(1,√3,√3) from the cross products. The six integer vectors are (0,0,1), (0,1,0), (0,−3,2), (−1,0,0), (3,0,−2), (2,−2,0). Their squared-form matrix on the six symmetric entries has determinant of magnitude 1152. This fixes K and δRic=tr(K)I−K in the calibrated frame. For a ball of volume 4πr³/3,

    δScal = 2(kXY/3 + kXZ/3 + kYZ)
    δA at fixed V = −(2π/15) r⁴ δScal + O(r⁶).

A single scale suffices for an interval if each squared-range slope has total error ≤e including calibration, differencing and the differentiated distance remainder. Then −3δL/r⁴ estimates k within 18e/r⁴, and |δJ+2δL|≤33e. The leading area error is ≤8πe, plus the independent ball remainder. A limiting identification needs e=o(r⁴). The blank must realize the closures accurately enough to include any drift leakage in e.

**Finite change.** Even if the displaced points fail to close, the two Euclidean squares are nonnegative. From the exact flat blank, for a finite curvature change k defined in the blank directions,

    −3(L+6e)/r⁴ ≤ k ≤ 3(J+21e)/(2r⁴)

provided e now bounds per-edge errors in the finite expansion, including the effect of changing directions on the curvature term. This can certify a sign. A single finite survey with no remainder control still allows the [hidden smooth deformation](screen_area.md).

## Discriminating controls

On a synthetic plane of constant curvature t times a line along (1,2,3)/√14, displace Y by (t,0,0). The spherical and hyperbolic cosine laws at ±.001 and ±.002 give δScal=2 to within 5×10⁻⁷ with the extrapolated derivative. Both reconstructions recover all six Ricci entries. Holding the right angle by assumption gives 3δ(DOX+DOY−DXY)≈−8.464 instead of kXY=27/14.

Conversely, any fixed product reading that always returns a mean of two Euclidean squared ranges is itself squared Euclidean distance in the direct sum. Both L and J stay nonnegative from the zero blank, even for one-sided, nondifferentiable displacements. Such readings alone cannot pass the opposite-sign check with a resolved nonzero signal. The open comparison is a geodesic calibration and controlled response to the independently weighed source, on the same region as the entropy test.
