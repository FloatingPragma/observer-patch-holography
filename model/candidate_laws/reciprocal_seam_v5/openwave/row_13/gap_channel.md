# Putting a neutral spacer between two colour triples

**OW-13, with the OW-14 and OW-15 reference held fixed.** Five homes
can test a separation channel with every contact left on. A large
delayed signal forces a higher conserved sweep price than the
[parity-qualified reference](../row_14/SELECTOR.md) on each arm.
Moving a neutral group one contact farther away can nevertheless
**raise or lower** that price, even with matched first-visit costs.

[Calculation](gap_channel.py) · [Receipt](gap_channel.json) ·
[Tests](test_gap_channel.py)

## Five ordinary reports

**2b.** Use the [ten World homes](../baryons/GUIDE.md) on job
`20261216-v5-r13952-02`, shot zero. The receipt repeats the manifest
hash and addresses. The seven receivers register the homes. These
are simulated follow-ups. Supply the occupied guide with its
[common primary tape](embedding.py), blank exterior, cumulative
electric links, faces and shortcut withheld. Park 4 at seat 9 on N
and 5 on P. Keep six positives and 455 or 544 respectively on seats
0–8. Assume the [signed colour sector](COLOUR_GUARD.md), a common
colour chart and repeatable preparations. The holders count A (6,2),
B (7,1,5), C (4,0), D (3) by left seat including waits. The separation
here is on this path. It has no calibrated proper length.

**2a.** On each fresh copy ask only seats 0–4 for their terminal names.
Let G require upper 4 at the centre 1557804352 and three positives in
seats 0–3. Seats 5–8 then also have three positives. Both outer groups
are neutral on N. On P one is neutral, the other has charge +3 in
thirds. Let C require G and three distinct positive colours on the
left. Keep every miss. Score

$$B=(4\Pr(C)-\Pr(G))/3.$$

On the assumed support this is the weight of G with **each side an
alternating colour triple**. In the 90 balanced colour words let W
have the ten signed determinant products as columns and let d be
the first, for the left and right triples, with squared norm 36.
The test checks the integer identity
$36W^T(4P_{\rm distinct}-I)W=3W^Tdd^TW$. A crossed partition on
the same layout gives $1/9$ instead of one. The score is an ensemble
comparison. A single hit does not assign a fragment history.

## A price prediction without opening a link

From any base sweep wait the sum of twelve independent uniform draws
on 0…262143 complete sweeps, independent of preparation. Read B at
any fixed offset. On separate copies read the [four-layer price](../row_14/SWEEP.md)
from a delayed sweep boundary, using fresh trials at each offset.
Sum all nine squared cuts divided by 108 per layer, including waits,
plus π/2 per active dressed odd answer with the supplied analyser.
Compare with fresh parity-passing copies in the **same** arm, omitting
the selector mark. The price bounds are in radians per sweep. Receipt rates and prices
use hundred-millionths.

| Arm | If delayed B reaches | Price excess above reference | If fully in this channel at any one date, excess above |
|---|---:|---:|---:|
| N | .014 | .77 | 3.75 |
| P | .022 | 1.16 | 4.62 |

The last condition suffices for the first column at **every** base
and offset, including mixtures with different split dates. Even so,
every delayed reading is below .092 N or .129 P for any input.
This rules out permanently occupying the whole channel. A delay
samples a window on independently stopped copies. The bounds do not
describe continuous survival within that window.

**Proof and errors.** Use the [numerical assumptions](../row_14/UNIFORM.md#finite-bound-and-replay)
and its 1,260 isolated sweep lines per arm. Their weights are conserved.
A delayed mean uses these weights with the computed line values to
.000121 for B and .0031 for price (norm below 25). This includes
changing to and from the approximate line frame at different offsets,
each within .00002 in Frobenius norm up to phase, and the stated
arithmetic allowance. No approximate frequency is propagated to a
large age. Allow an additional .0001 on B and .001 per price,
including bias. These require errors at most .00006 per C and G
rate and .00004 per odd rate and mean of $E_j^2/36$.

On every computed line and offset the price satisfies
$D_i\ge3.09+71B_i$ on N and $D_i\ge2.912+59B_i$ on P.
Average with the common weights, subtract .000221 from the indicated
B threshold and .0041 from the resulting price. Subtract the
[selector ceilings](../row_14/selector.json) 3.28775655 or 3.02853998
plus .001 to obtain the first margins. To check the last column,
let Y contain the 16 N or 32 P orthonormal channel coordinates of
the line frame at the proposed split offset. For any diagonal line
score s the restricted mean has matrix $Y\,\mathrm{diag}(s)Y^*$.
Cholesky residuals below $10^{-10}$ give the following floors up to
rounding, over all four split offsets and all four B offsets.

| Arm | Price | B |
|---|---:|---:|
| N | 7.0488 | .01436 |
| P | 7.6589 | .02238 |

A unit vector of channel coordinates has line weights given by the
squared entries of its image under $Y^*$. Complete sweeps change
only the phases there, in either time direction. Convexity covers
mixtures. The same error allowances apply. The thresholds test a
specific sustained **rate**. Dropping the delay fails, since a sharp
channel launch gives B = 1 immediately and the price norm is below 25.

## A failed monotonicity test

Start the two alternating triples on each listed sharp layout.
Here + denotes a positive rank. Move the neutral quartet one seat
outward, leaving the 4 spacer in the centre instead of at the end.
No gate changes. The signed cut multiset, both A odd rates and the
sum of all eight initial odd rates agree within each comparison.
These last eight are separate questions at launch, before any visits.
Prices and B are delayed predictions, open minus compact, at offset zero.

| Arm | Compact | Open | ΔB | Δprice |
|---|---|---|---:|---:|
| N | `4++5+5+++` | `++5+45+++` | .00649 | +.08714 |
| N | `45+++5+++` | `5+++45+++` | .00647 | −.05515 |
| P | `4+++5+++4` | `4+++45+++` | .00351 | +.03667 |
| P | `+4++5+++4` | `+4++45+++` | .00168 | −.02343 |

The placements were chosen in analysis. All four increases of B
and both price signs survive the allowances. The position-resolved
launch records differ. Any constant per arm cancels, including
[uniform charge offsets](../baryons/REACTION.md). These comparisons
price the channel under uninterrupted motion. They leave preparation
work, escape beyond the guide, independently retained constituents
and the relation to rest energy open.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v5.openwave.row_13
.venv/bin/python -B -W error -m "$p.gap_channel"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_gap_channel"
~~~
