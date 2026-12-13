# Add known work around the stationary charge

**Eight exchanges increase the stationary electrical energy by 1/9. The outside electrical receiver sees zero change.** Leaving one exchange out gives the receiver a signed change of −1/9 in electric thirds after one count. The two numbers use different units. The electrical increment also survives replacement of the negative single by its precursor double.

[Measured comparisons](readings.json) · [Calculation](measure.py) · [Collider replay](meter.mjs) · [Independent tests](test_enclosure.py) · [Finite proof](Enclosure.lean)

## What would weigh the source?

The [record mass theorem](../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/RecordMass.lean#L56) gives a short route. Suppose a receiver records μ₀ = k m and μ₁ = k (m + Δ) against the same zero. A known increment Δ and a common nonzero response k give m = Δ μ₀ / (μ₁ − μ₀). The reading would have to track total energy. For a particle mass, the empty comparison would also have to remove the supplier and apparatus contribution. Here we test the response premise first, even granting the favourable hypothesis that a stationary field increment contributes in full.

## What the observers do

Use [footprint 79044661257994](../catalogue_balance/README.md), release 20261203-electric-seams-v1, run level202-r7904, manifest SHA-256 c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac. Add 1553752000 to each address. The [archive](../light_balance/support/receipts.json) supplies the contacts and the first thirteen load and charge readings. The openings, balanced stationary gradients, common c5 covariance and all subsequent comparisons are simulated. These are finite apparatuses on those contacts.

Enclose the two hexagons sharing 664–996. Neither endpoint moves. A colour from outside changes places with a vacancy or neutral upper inside at each crossing. The exchanges are booked with the field parked. Each inward transfer adds one electric third to the outward reading. Use the [two arrival counts](../light_balance/support/PHASE.md) on separate calibration copies, one c3 record apart, with the declared action and bracket. The product of the complex contrasts has argument −Δ/3 on the tested branch. All prices here lie within one principal interval and the product visibility exceeds 0.98. Rounding each ideal probability to fourteen decimal places changes the recovered price by less than 10⁻¹¹ on these cases. These are expected rates. No counts were sampled.

For a conservative resolution check suppose each of the 56 binary settings is sampled independently N = 2²⁴ times. Hoeffding and a union bound put every complex contrast within radius ρ = 2√(log(112/0.01)/N) of its expectation with at least 99% probability. Even allowing two radii from expectation, the summed phase changes the price by at most 3 times the number of crossings times arcsin(2ρ / minimum visibility). That is below 0.072 on eight and 0.018 on two, resolving the signs and the 1/6 difference from the vacancy control. This estimate assumes the declared calibration and no systematic errors.

| Configuration | Field work | Outside change after one count |
| --- | ---: | --- |
| Three loops, two crossings | −1/18 | zero |
| Open four additional faces and retain the two exchanges | −233/4536 | +1/9 at 645 toward 690 |
| All eight crossings, fresh balanced preparation | 1/9 | zero |
| Same eight with the precursor double | 1/9 | zero |
| Move the lower from 664 to 689 before preparing the stationary gradient | 5/18 | zero |

The first two exchanges are 667 with 666 and 688 with 691. Neither single exchange alone leaves the three loops stationary. A fourth face through 688 and 691 exposes the missing return. In the enlarged apparatus retain the four additional complete faces touching the first three, as well as 665–670 and 998–1004. All ten enclosed owners have their three contacts. The two additional links have no face in this apparatus. The two-exchange control keeps the original thirteen readings and starts added owners vacant.

For the eight-exchange rows put colours at the eight incoming sites and 996, with lowers at 664, 645 and 969, upper at 688 and vacancies elsewhere. The same unshifted branch can be obtained from the double at 664 and vacancy at 688 by a strict opening. Leave that opening pending for the double control and hold material service during its field read. The single and vacancy trials admit only quiet services on every link before and after. Omit 688–691 on the single trial to obtain the negative control signal at 645. Changing the preparation between rows changes the background. Only the before and after readings within a row price the switch.

## Why no later wait recovers the missing signal

Let r indicate the enclosed sites, D read outward sums and C list oriented faces. The full change is g = Dᵀr. Every closed face satisfies DC = 0, so Cᵀg = 0. The face update leaves this difference fixed indefinitely, even over a common propagating field. Only the crossing links change. This argument also applies to any completion preserving the cut and balanced preparation. Prices from the two-exchange chart do not transfer to a completion with extra crossings.

In the [field quadratic](../closed_field_work/README.md) the magnetic term cancels and the mixed contribution vanishes by the same closure. Thus 36 Δ = ‖g‖² + 2 rᵀDE. With eight crossings and enclosed charge −2 this gives 4. Moving the lower outside gives 10. The contrast measures the enclosed charge and cannot separate the double from the single. The comparison includes the field work of the suppliers. Total material and controller work have no independent calibration here.

The [proof](Enclosure.lean) gives the bill, persistence and the zero gain forced by an unchanged reading for a nonzero increment. It applies to free electrical readings away from the cut. A forwarded boundary report, a detector interacting across the cut or an independent clock responding to total energy is a different experiment. In particular this does not exclude a [weighted reading on another source](../../row_26/catalogue_source/stress/joint/NOTE.md). OW-02 needs an independent mass reference or calibrated inertia before the anchor can be used.

## Replay

From RER with the adjacent Collider and mounted archive, run

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_02.enclosure
python3 -B -W error -m "$m.measure" ../large-defect-collider
python3 -B -W error -m pytest -q -p no:cacheprovider --pyargs "$m.test_enclosure"
~~~

The test suite also runs without the mount. From Lean, check the proof with `lake env lean -DwarningAsError=true ../model/candidate_laws/reciprocal_seam/openwave/row_02/enclosure/Enclosure.lean`.
