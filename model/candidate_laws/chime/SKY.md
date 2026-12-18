# 2b · Can the echoes of a settled sphere be direct light in a static patch?

**On the tested spheres this identification fails.** Observer 0 can distinguish several relays that any de Sitter static patch would place at the same point. The test concerns the signal that carries the journals. An observer might reconstruct a different light signal and different clocks from the field.

## Preparation and record

[sky.py](sky.py) runs a fresh, nondestructive exchange on the complete contacts of [a settled Chime sphere](sphere.py). Each tagged report advances one gateway per local exchange. The first recipient of a tag at each home records the supplying gateway. A reply goes back along those gateways with no turnaround delay. The receiver counts exchanges from its own first tag. Only observer 0 compares the departure and return of a circuit. No one compares absolute timestamps. The count is exact for this instrument. Its calibration to proper time is a hypothesis under test.

`measure(log)` saves the digest of the settled repair tape and the arrival records from the earlier journal exchange. It then saves times of fresh echoes at 0, indexed by responding observer. The entries of `echo`, `via_far` and `via_first` time trips from 0 through, respectively, no intermediate relay, the far relay D or the first selected relay I, then through the indexed observer and back to 0. The delayed control inserts one exchange at I. The function `decode(raw)` uses only these receipts, the two sets of tagged clock readings and the journal arrivals. It has no access to triangle positions, charges or quadratures.

The agreement of the ordinary echoes with twice the journal arrival counts checks the signal model against the original records. Changing a load while holding the contacts fixed leaves these timings invariant. This reader cannot identify an effect of matter on the inferred metric.

## Which predictions are withheld?

In the OPH spacetime paper, see *Clocks and echoes* and *Ruler and clock make a static patch of de Sitter space*. Write the optical distance as the one-way travel time in central ticks, with radius H measured in those units. For direct light between stationary sites, the optical geometry of a de Sitter static patch is hyperbolic. A relay at central optical distance a has clock rate q = sech(a/H) relative to 0. This follows by eliminating areal radius from the two radial readings in the paper.

1. Observer 0 sends tags at 0, 7 and 23. The first two fix the clock ratio of I. The third tests that the rate stays constant. The same ratio at D is withheld. The measured rates are both 1 at positive ranges. The fitted inverse radius is zero. This agrees with the flat limit and gives no finite de Sitter radius. With unknown physical tick errors a sufficiently large radius can approximate those ratios.
2. Observer 0 chooses the first farthest relay D by ordinary echo and calls its half return L. Retain **all** relays J with half return a = floor(L/2) whose circuit 0 → D → J → 0 lasts exactly 2L. Their distances to D must be L − a. The triangle inequality is saturated. In hyperbolic space, as in flat space, the shortest segment from 0 to D is unique. All those J therefore occupy the same point on it. Pick the smallest address I among them. **Every withheld circuit 0 → I → J → 0 must return at 2a**, for every radius. All circuits use the same clock at 0. This second test does not need the relay clocks.

| Homes | D | I | a | L | Predicted return | Largest return | Relay giving it | Failures excluding self | Error floor |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 20 | 13 | 2 | 2 | 5 | 4 | 8 | 16 | 5 of 5 | 0.425 |
| 80 | 52 | 23 | 5 | 11 | 10 | 20 | 70 | 10 of 10 | 1.140 |
| 320 | 208 | 93 | 11 | 23 | 22 | 42 | 281 | 20 of 20 | 2.196 |
| 1,280 | 832 | 372 | 23 | 47 | 46 | 86 | 1124 | 40 of 40 | 4.318 |

These are exact counts on levels 0 through 3 with seeds 1801 through 1804. Repeating each level with seed 42 gives the same counts. The largest return is a summary of all withheld readings. The self circuit agrees on every sphere and the delayed circuit adds exactly one count everywhere. Reproduce from this directory with NumPy installed.

```python
from sphere import settle
from sky import audit

for level in range(4):
    print(audit(settle(level, 1801 + level))["analysis"])
```

## How much error would the interpretation require?

Let x be the measured optical distance between I and J, the excess of the held return over 2a. Suppose every inferred pair distance can shift by at most e. Put t = a/L and take the point at fraction t along the corrected segment from 0 to D. In Euclidean space the squared distance of I to this point is the weighted sum of its two squared endpoint distances minus t(1−t) times the squared length of the segment. In hyperbolic space that expression is an upper bound by geodesic triangle comparison. The same holds for J. Thus a necessary condition is

```
x − e ≤ 2 √[(1−t)(a+e)² + t(L−a+e)² − t(1−t) max(L−e,0)²].
```

The last column gives the threshold e for the largest excess, rounded to three decimals. It bounds errors **per inferred distance**. If each central circuit time has error at most δ, subtracting two half echoes gives distance errors at most 2δ. Even δ = 1 tick fails on the two largest spheres. The bounds assume that repeated paths represent stationary, reciprocal optical distances.

## What remains open

Central echo counts alone allow any H by assigning each relay the dimensionless radius tanh(a/H). No independent shell area has been acquired. The failed cross comparison rules out reading these exact contacts as stationary sites joined by direct light in one static patch. Routed traffic can follow many paths through a reconstruction. The inference leaves open how a bulk observer times its own light signals. To use the paper's positive implication, match independently timed signals, stationary clocks and area measurements to the same field preparations. Preserve the cross circuits as predictions. A fitted rescaling of the relay counts alone cannot supply those observations.
