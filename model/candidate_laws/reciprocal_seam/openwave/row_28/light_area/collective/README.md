# One transfer measures 1,059 loop responses on Level 202

[Four chains of receivers](markers/README.md) distinguish four marks through twelve groups. A mark made at observer 0 can arrive too late for the next group of first responses.

**Move one colour from 1597151106 to observer 0, then let the disturbance travel freely.** Neighbours pool signed electric differences against a parked copy. Thirteen comparisons after release determine all 1,059 local response coefficients. They predict a separate transfer from 1597151113 to observer 0 through twelve comparisons, including all 15,600 nonzero link readings. These are simulated means from many receivers, with no claim of statistical independence.

[One transfer](single.json) · [Decoder](single.py) · [Four-decimal comparison](cover.json) · [Replay](cover.py) · [Optical area](AREA.md) · [Tests](test_collective.py) · [Design](DESIGN.md)

## What the observers compare

Both cuts of release `20261203-electric-seams-v1` reproduce the [3,768 surveyed rows](../ports.json). The manifest SHA-256 values are `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47` and `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. Mounted verification checks the manifests, geometry and relevant rows. Nine isolated owners send no link reports to observer 0. The registered chart includes their corners.

The launches are simulated follow-ups. On matched copies use the [balanced exchange](../../../row_14/transfer_clock/README.md) with three named spectators. At release the difference is −1 charge third on the oriented launch link and zero elsewhere, with equal initial magnetic readings. Use the [c2 and c3 step](../../../../SPEC.md#declared-construction) and a continuing record for each participant. Each endpoint records its outward sign. Pool readings at equal local counts from release on this schedule.

The study began with [439 settings](pilot.py) on disjoint pairs of 878 interior faces. On their common link a unit transfer changes the reading on a different link belonging to just one of the two. Up to the observed signs that change gives one coefficient. The two coefficients per setting reproduce 5,891 further link comparisons and the first eleven steps of the reserved transfer 1106 → 1118 (address suffixes). We then reused this transfer for the following inversion. Both studies are retrospective.

## Invert the moving signal

Write C for oriented link-by-face incidence, xₜ for the link differences against parking and yₜ = Cᵀxₜ for the signed rim sums. Clock step h and weight aᵢ enter as kᵢ = h²/aᵢ. The free step implies

    x₋₁ = x₀,     xₜ₊₁ − 2xₜ + xₜ₋₁ = −C zₜ,     zᵢₜ = kᵢ yᵢₜ.

At launch only faces 1 and 5 have nonzero y. The first change on 1597150785–1597150796 is −1/9. Only face 1 contributes there, so k₁ = 1/9. For any t this fixes z₁ₜ. Each internal link gives the difference of its two neighbours' z values. A tree of at most 13 hops from face 1 fixes every z. On the first nonzero sum at face i, divide zᵢₜ by yᵢₜ. The decoder receives no weights, target or h. With the declared h = 1/3 the inferred weights sum to **1,761 face units** for the aperture. Every weight matches the separate corner census.

Both launch faces lie at depth one. The earliest unsurveyed face can acquire a rim sum at comparison 12, so it can change a link only from 13 onwards. At 13 use only links with both incident faces known. **111 faces first respond at 12.** Doubling one of their weights preserves every earlier reading including x₁₂. The next comparison distinguishes it. Thus 13 is minimal for this source and detector with independently variable positive weights. The changed weight is a control.

The smallest first sum exceeds 1.65 × 10⁻¹⁶. For an exact unit write and absolute error ε = 10⁻²⁴ per signed difference, rim errors are at most r = 46ε. A threshold r separates earlier zeros from first arrivals. Use the first detected sum per face. The anchor coefficient error is at most ε. The true anchor sum has magnitude at most one and the largest k is 1/9. Propagating at most 13 differences bounds absolute coefficient error by

    [52ε + ε(1+r) + 2r/9] / [min |first sum| − r].

This is below 3.81 × 10⁻⁷, or 0.0052 percent relative. The second-transfer prediction uses exact means. No such physical sampling precision is claimed.

## A less sensitive instrument

[530 paired transfers](cover_pairs.json) cover all 1,059 faces, including the boundary. This reaches the minimum for single-link launches with a single subsequent comparison and arbitrary independent coefficients. Each touches at most two faces. Round changes to four places and allow ±0.0001 per change. All inferred intervals are positive.

Wind one colour around face 0. With G = CᵀC the first contribution to a new rim is the sum of (−Gᵢⱼ) kⱼ yⱼ over its preceding neighbours. All nonzero off-diagonal multipliers are positive. The winding gives one sign on all adjacent faces at release. Induction gives the sign and first response at every successive distance. The [free propagation](cover.py) verifies all twelve groups.

| Group | Comparisons from release | Faces | Exact weight | Four-place bound |
|---:|---:|---:|---:|---:|
| 1 | 0 | 4 | 10 | 9.971–10.033 |
| 10 | 9 | 146 | 236 | 235.474–236.573 |
| 11 | 10 | 160 | 267 | 266.336–267.660 |
| 12 | 11 | 168 | 259 | 258.402–259.528 |

The weights use 1/(9kᵢ). The common factor cancels from ratios. The **rise and fall** survives the errors. It also occurs at comparisons 9, 10 and 11 of the single transfer, with weights 233, 270 and 251. There the two activated rims start with opposite signs. [Interval propagation](cover.json) through every shortest path excludes cancellation on all surveyed rims. The final group at 12 of that transfer may be incomplete beyond the survey. The turnover precedes it. The four-place data establish these arrivals by the step theorem. They would not resolve the smallest remote sums directly.

## Consequence for the vacuum proof

The [three-section theorem](../../vacuum_source/front/README.md) needs areas of the **same marked light front**, at distinct common affine advances before caustics, with the stated curvature and initial shape constraints. On its expanding branch a strict peak implies ΛA > 12π at the starting cut. Suppose the winding groups give proper areas of those sections in common units and these disjoint face groups count towards the same proposed screen area W. Use groups 1, 11 and 12. Summing all twelve lower bounds relative to the first gives W/A > 162. Thus **ΛW > 162 × 12π** by [the finite implication](../../vacuum_source/front/Front.lean). This contradicts ΛW = 12π under that joint interpretation.

The measurements count which receivers respond for the first time. The members change, a link can relay a disturbance and a rim can combine many paths. No observations identify a complete moving front of fixed generators or its proper area. This excludes using these groups for that task with the stated assumptions. It gives no measured value of Λ.

## Replay

From the repository root run

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_28.light_area.collective
d=model/candidate_laws/reciprocal_seam/openwave/row_28/light_area/collective
python3 -B -m "$m.single" | diff - "$d/single.json"
python3 -B -m "$m.cover" | diff - "$d/cover.json"
python3 -B -m "$m.measure" | diff - "$d/record.json"
python3 -B -m pytest -q -p no:cacheprovider "$d"
~~~

The single and measure commands accept `--mounted` with the release observations directory. The four-decimal replay uses the same frozen port file.
