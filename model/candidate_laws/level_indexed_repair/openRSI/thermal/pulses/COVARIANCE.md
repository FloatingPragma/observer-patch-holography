# Five contributions without extra grants

**2a and 2b · OW-19 · bounded Level 202 opening 1486.** Let 3 and 10 alternate single purchases, beginning at 3. On command 1, observers 19 and 40 report equal variance and zero covariance for sums over one through five consecutive purchases. The sixth breaks the pattern. This retrospective test uses the [pulse archive](records.json.gz) and needs none of the extra grants in the [four-donor test](../STREAM.md).

## What the observers count

Observer 19 receives from 8 and observer 40 from 23. Each counts issues through collecting door 0 minus issues through collecting door 1. Keep their two readings in that order, including zeros. Each leaf uses its own receipts and issues. The two labels specify contacts. No spatial axes, lengths or elapsed times enter.

The [acquisition](acquire.py) saved the eight ordered books for each run. To recover individual purchases, use the supplied donor order and clearance between purchases. Follow the donor's next issue, match the recipient's next entry and continue from that recipient to collection. Only one unit is moving. The [reader](covariance.py) consumes every entry this way. The two leaf books alone lack these cuts.

The pair repeats every 40 purchases through all 1,040. Use each of the first 40 starts once, continuing into the next recorded cycle when needed. This gives an exact population of overlapping windows. Both intake priorities agree. The 26 repetitions provide no independent trials.

## A test that can fail

Write $Z_j$ for the pair and $S_n$ for the sum of $n$ consecutive pairs. Both components have mean zero. For $1\le n\le 6$ each has variance $n/10$ in $S_n$. The table gives **40 times the covariance between the two components**.

| Command | 1 | 2 | 3 | 4 | 5 | 6 |
|---|---:|---:|---:|---:|---:|---:|
| 1 | 0 | 0 | 0 | 0 | 0 | −1 |
| 0 | 0 | −2 | −4 | −7 | −10 | −11 |

On command 1 the directed cross products at lag three sum to −2 for 19 first and +2 for 40 first. They cancel in the block sum. All four lag products sum to zero at gaps one, two and four. At gap five the two cross products sum to −1 and 0. These are correlations between readings at different purchases. They establish no direction of travel.

For either fixed sign convention $X_j=Z_{j,19}\pm Z_{j,40}$, command 1 therefore gives covariance $I_5/5$ for five successive scalar readings. **Any subset of those five has sum variance equal to its size divided by five.** This supplies the statistical hypotheses of the [finite variance theorem](../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/CollarPremiseDerivation.lean) on this sample. The readings correspond to successive admissions from two donors.

The sampling matters. Starting at purchase one, eight disjoint groups of five also give covariance $I_2/2$ for the two sums. Ten disjoint groups of four give cross covariance $-1/10$. At length 40 both sums vanish on every start. The experiment establishes neither variance growth at large dose nor a radial law. Predicting excess gravity still requires measured mass per contribution, radial spacing and a link from this same source to motion and light.

Run `python3 -IBS covariance.py` here. For acquisition and independent service replay see [the pulse test](README.md#reproduce).
