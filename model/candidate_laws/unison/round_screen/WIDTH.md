# Do the five echoes select an interval of width π?

**2b · No unique physical width follows.** The supplementary endpoint clock gives a fitted width of 1.005π. The local pulse clock gives 1.066π over the same five trips, with widths from 0.691π to 1.334π on overlapping triples. A six-write timer with an analytic change of clock gives exactly π without using a mirror location. All five observed round trips actually last six writes.

[Measurement plan](SERIES_PLAN.md) · [Source series](series.json) · [Reader](width.py) · [Results](width.json) · [Controls](test_width.py) · [Interval theorem](INTERVAL.md#a-comparison-using-a-neighbouring-mirror)

## Which events enter

One Arc settlement on seed 4804 has a quiet prefix of 96 writes and a clock impulse at opening 97. Home 0 sends after writes 173, 177, 181, 185 and 189. Home 15 detects each after three further writes and answers at the next opening. Home 0 detects the replies at 179, 183, 187, 191 and 195. The last arrival coincides with the active stop. The reader checks both delivered commitments, recorded drives, detection thresholds and clock columns. The detector subtracts a pilot tail after each detected crossing. In the separate muted run omitting the fifth reply removes the fifth home return. The relay listener also reports extra crossings at 193, 194 and 195 on that control. Its response budget was already exhausted. Attribution uses the detector and its calibration.

Use the [original clock conversions](echo.py). Uniform writes count π/51 per step. The local clock multiplies closing-pin readings after smoothing at width 4 and delay 51. The medium and narrow controls use widths 3.5 and 3. Early uses width 4 and delay 41. All four divide accumulated phase increments by the product at age 87 times 51/π. The global log ratio uses the [uniform angular oscillator](STANDARD.md). It cannot read the last return because opening 196 never occurred.

**Supplementary endpoint ratio.** This is a different reader evaluated on all five trips. At boundary j it takes log(hm/2 − Pⱼ/Zⱼ), with m the pin coefficient, h the drift, Pⱼ the preceding half-step rate and Zⱼ the just-completed pin. Both projections use the entire surface. In the noiseless impulse response the argument equals −cos(θ/2) cot(jθ), counting from the clock launch. Indeed Zⱼ is proportional to sin(jθ) and Pⱼ to cos((j−1/2)θ) in the same units, with sin(θ/2) = hm/2. This is the same ideal logarithmic law as the adjacent-rate version. It shares the wave and uses a supplied half-kick correction. It was introduced after the missing final mark and is kept separate throughout.

## An unequal-spacing comparison

Write e,r for the emission and return clock readings of a trip. Form midpoint t = (e+r)/2, half-time v = (r−e)/2 and F = sinh v. For the [ideal mirror equation](INTERVAL.md#a-comparison-using-a-neighbouring-mirror) with interval half-width d, separation χ and an unknown clock origin t₀,

    F = p cosh(t−t₀) + q cosh v,
    p = tan χ/sin d,          q = p cos d.

All clock coordinates retain their assigned scales. For width π, q vanishes. Fit A cosh t + B sinh t to F on trips 1 and 3 as in the series plan. Use each remaining measured midpoint, without assuming equally spaced midpoints. The discrepancy is observed v minus asinh of the fitted value. Since the measured return enters the midpoint, this is an equation check. The [original emission-based forecast](series.py) is the separate test of predicting the return. Both use the same width-π relation.

| Clock | Trip 2 | Trip 4 | Trip 5 | Effective χ, radians |
| --- | ---: | ---: | ---: | ---: |
| Uniform writes | +0.00541 | −0.01653 | −0.04508 | 0.17843 |
| Local | +0.00064 | −0.00407 | +0.00287 | 0.18219 |
| Medium | +0.00070 | −0.00771 | −0.00272 | 0.18345 |
| Narrow | +0.00035 | −0.01378 | −0.01243 | 0.19058 |
| Early | −0.00127 | −0.00777 | −0.02468 | 0.17636 |
| Log ratio | −0.00011 | −0.00039 | missing | 0.18412 |
| Supplementary endpoint ratio | −0.00057 | +0.00013 | +0.00069 | 0.18504 |

For an exploratory estimate of the width, fit all three linear columns cosh t, sinh t, cosh v to F. Subtracting the sample mean of t first leaves p² = A²−B² unchanged. Require A > 0, p² > q² and |q| < 1, which enforce the direct branch with χ < min(d,π−d). Recover 2d = 2 acos(q/p) and χ = atan √(p²−q²). With three trips this solves three equations. With all available trips it is an unweighted least-squares diagnostic. A dash denotes an inadmissible fit.

| Clock | Trips 1–3 | Trips 2–4 | Trips 3–5 | All available |
| --- | ---: | ---: | ---: | ---: |
| Uniform writes | — | — | — | — |
| Local | 0.922 | 0.691 | 1.334 | 1.066 |
| Medium | 0.915 | — | 1.369 | 1.016 |
| Narrow | 0.965 | — | 1.399 | 0.919 |
| Early | 1.131 | — | — | 0.455 |
| Log ratio | 1.010 | 0.985 | missing | 0.995 |
| Supplementary endpoint ratio | 1.048 | 0.983 | 1.005 | 1.005 |

Widths are in units of π. The uniform clock admits an exact constant half-time. The unrestricted linear fit then sets A and B to zero, outside the mirror family. The other clocks also change both the predictors and response. The triples overlap, and full design condition numbers are about 20–45. These differences are sensitivity diagnostics on one run. They provide no independent uncertainty interval or model selection probability.

## Two checks on physical interpretation

1. **A control with no location.** Take the five emission ages j, answer at j+6 on a timer, and read both events at log tan[π(j−51)/102]. This deterministic control gives χ = 3π/51 and width π exactly by the tangent addition law. The computed half-time errors are below 10⁻¹⁴. The same reasoning explains the strong endpoint fit when one oscillator dominates it. The muted trial supports a dependence of the actual fifth arrival on the relay. Its elapsed count alone cannot distinguish the mirror geometry from fixed latency.
2. **An independent placement check.** The [supplied chart](geometry.py) puts the transmitting corners 166 and 163 at distances 0.23245 or 0.27603 radians from the responding corners 415 and 408. The dipole midpoint separation is 0.23295. The clock corner 0 is 0.33864 radians from either responding corner. Every fitted width-π angle above is smaller even than the shortest dipole endpoint distance. The source and detector have finite extent. The observed threshold includes propagation, processing, temporal binning and response to the pulse shape. Identifying that threshold with a prompt round-trip light signal between the stated points is unsupported.

A discriminating follow-up would vary the responding station, preserve the independently chosen clock scale, measure the response delay at each relay and reserve returns at new separations. A physical curvature claim would additionally require an independently justified proper-rate standard and free motion of the compared stations.

Run `python3 -B -m model.candidate_laws.unison.round_screen.width` at the repository root to verify the receipt. Add `--write` to regenerate it.
