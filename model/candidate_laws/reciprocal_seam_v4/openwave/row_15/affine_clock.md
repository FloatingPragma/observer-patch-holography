# Can a common rescaling of the clock recover all four phases?

**No gain between −1,200 and 1,200 works, even with an arbitrary zero and a separate turn count on each line.** Seven forward and five reversed assignments can match the first three lines within the calibration errors. Every one misses the fourth phase by more than .106 radians modulo a turn. A higher-turn example shows why the range matters.

[Branch intervals](affine_clock.json) · [Exact rational calculation](affine_clock.py) · [Controls](test_affine_clock.py) · [Four-line source](../row_13/steady_floor.md)

Use the same ten occupied holders 1557806147 through 1557806862, with four continuing counts per sweep including waits. The Level 202 wiring uses radius 7,904 of release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. This is a new inference from the [simulated spectral receipt](../row_13/steady_floor.json). No additional runs or settings were fitted.

On each of the four individually prepared sweep lines read the stationary duration price F by summing the pre-visit electric and odd frequencies with their calibrated weights. Use the complete sweep phase exp(−iq) for the second reading. It could be read with the [two bypass ports](../row_13/steady_pair.md#what-the-holders-do) referenced alike on all lines. Their bright rates are (1+cos q)/2 and (1−sin q)/2. Alternatively [balanced timing arms](relative_clock.md) can compare each later line directly to the first. The four phases used here come from the source sweep calculation. The line preparations, alignment, common reference and spectral calibration are supplied.

| Line in order of F | F per sweep | q in radians |
|---|---:|---:|
| A | 3.006055755 | 1.996085594 |
| B | 3.068161192 | 1.762801404 |
| C | 3.852474153 | 2.646668119 |
| D | 3.904694652 | 2.914479867 |

Allow ±d = .0001 per price and ±e = .00001 per phase, including numerical error. The angle allowance also suffices for bypass rate errors of .000003 on each quadrature at unit visibility, since the angle error is at most asin(2√2 × .000003). A common phase shift is free. For relative measurements fix A as reference and require each relative angle error below e.

## Hold the last phase out

Test a single affine conversion, written with t ≥ 0 and orientation s = ±1 as

    s qᵢ + 2π nᵢ = t Fᵢ + b.

Absorb the turn on A into b. With t ≤ 1,200 the data ranges imply 0 ≤ nᵢ ≤ 172. For each assignment on A through C, intersect the gain intervals for every pair i < j

    [ (s Δq + 2π Δn − 2e)/(ΔF + 2d),
      (s Δq + 2π Δn + 2e)/(ΔF − 2d) ].

These inequalities say the three possible intervals for b intersect pairwise. Real intervals then have a common point. The tests also exhibit a feasible midpoint for every surviving assignment using only price errors.

For gain interval [a,c] the predicted lifted fourth phase minus its measured principal value, both oriented by s, must lie between

    maxᵢ [s(qᵢ−qᴅ) + 2π nᵢ + a(Fᴅ−Fᵢ−2d) − 2e],
    minᵢ [s(qᵢ−qᴅ) + 2π nᵢ + c(Fᴅ−Fᵢ+2d) + 2e].

Both slopes are positive. No turn multiple lies within .120 of any forward interval or .106 of any reversed one. For example, forward turns 1 and 13 on B and C allow gain 97.2480–97.2846 and miss D by over 1.451. At .106 radians the two-dimensional bright-rate vector differs by at least sin(.053), so at least one port differs by more than .037. This is a consistency check with a withheld phase on an explored bank. The branch receipt lists the two integer turns, then lower and upper gain and the gap to the nearest turn, the last three in billionths rounded outwards for gain and downwards for gap. The tests bound 2π by rational alternating sums.

## Why an unrestricted answer requires more calibration

At t = 1,210.6 the turns (0,12,163,173) give a common b with every price shift below .000065 and the phases unchanged. More generally any t ≥ π/d permits rounding each target to its nearest turn and absorbing that discrepancy into the price uncertainty. These are alternatives consistent with the error bars. They do not show the exact source prices obey the conversion. The reported gain range is an exploratory sensitivity limit. No separate observer law imposes that ceiling.

The conserved duration comparison distinguishes the low band from the tested splits. The [ordered cycle](closed_turn.md) explains why it need not generate their relative phases. This comparison supplies no absolute rest energy or universal clock.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_15
.venv/bin/python -B -W error -m "$p.affine_clock"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_affine_clock"
~~~
