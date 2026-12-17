# OW-13 · Offline check on the ten shared origins

Use Python 3.10 or later from the repository root. Both commands need
only the standard library. The first reads 49,581 bytes of JSON.
The second changes temporary copies to check that bad evidence fails.

~~~sh
python3 -I -B openwave/13/v5/headline.py
python3 -I -B openwave/13/v5/test_headline.py
~~~

[Receipt](RECEIPT.json) · [Replay](headline.py) · [Tests](test_headline.py) ·
[Independent review](../../../model/candidate_laws/reciprocal_seam_v5/openwave/row_13/AUDIT.md)

## Exact copies and roles

| File | Repository source | Role |
|---|---|---|
| [manifest](data/manifest.json) | [Level 202](../../../model/candidate_laws/reciprocal_seam_v5/cloud/receipts/level202-r13952/manifest.json) | Job 20261216-v5-r13952-02, seed 2026120202, shot zero |
| [origins](data/origins.json) | [Shared reports](../../../model/candidate_laws/reciprocal_seam_v5/openwave/world/origins.json) | Seven receivers |
| [guide](data/guide.json) | [Named rows](../../../model/candidate_laws/reciprocal_seam_v5/openwave/baryons/guide.json) | Joined reports and contact ranks |
| [ruler](data/ruler.json) | [Separate pilots](../../../model/candidate_laws/reciprocal_seam_v5/openwave/baryons/ruler.json) | 36 simulated echoes |
| [lines](data/lines.json) | [v5 terminal rates](../../../model/candidate_laws/reciprocal_seam_v5/openwave/row_13/lines.json) | Four settings plus six pairs at two phases, four offsets |
| [steady_floor](data/steady_floor.json) | [Signed calibration](https://github.com/FloatingPragma/observer-patch-holography/blob/archive-2026-12-17/model/candidate_laws/reciprocal_seam_v4/openwave/row_13/steady_floor.json) | Eight lowest stationary prices and split overlaps |
| [steady_bridge](data/steady_bridge.json) | [Isolated sides](https://github.com/FloatingPragma/observer-patch-holography/blob/archive-2026-12-17/model/candidate_laws/reciprocal_seam_v4/openwave/row_13/steady_bridge.json) | Independent minima when withholding one link |
| [steady_end](data/steady_end.json) | [Terminal control](https://github.com/FloatingPragma/observer-patch-holography/blob/archive-2026-12-17/model/candidate_laws/reciprocal_seam_v4/openwave/row_13/steady_end.json) | Lag bounds, neutral test input and expected rate |

The program checks the v5 manifest SHA-256
`e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`,
the recorded join identifier and the ten common report bytestrings.
It checks the v4 files against SHA-256 values in the v5 receipt.
The archives differ. The [matrix identification](../../../model/candidate_laws/reciprocal_seam_v5/openwave/row_13/embedding.py)
on this fully occupied path is what permits reuse of the three calibrations.
The full streams, pilot simulation and 6,300-line eigensolve are outside
the offline run. See the [v5 calculation and tolerances](../../../model/candidate_laws/reciprocal_seam_v5/openwave/row_13/README.md)
for how to regenerate the numerical inputs.

## What the program checks

**2b · Registration.** Decode each home report. For its lead pattern,
the four comparison coordinates are (3728−b,c,c,c−2) with opening
counts c,b. The [two anchor choices and two projections](../../../model/candidate_laws/reciprocal_seam_v5/openwave/world/frames.py)
reproduce all seven counts from each receiver's view. The replay checks
reciprocal priorities and rebuilds the layers. It compares the pilot's
first change, first joint hit and additional visits against all 36
directed positions. Matching projected coordinates do not suffice for
matching origins. The extra 1–6 link stays out of the matter trial.

**2a · Terminal bounds.** The program recovers each Hermitian effect.
For pair i,j let m be the mean of the two diagonal rates. The complex
entry is (p₊−m)−i(pᵢ−m) for relative phases 1 and i. Integer leading
principal minors test the two- and four-line inequalities after shifting
by 10⁻⁵ operator error plus 10⁻⁷ for rounding. All later sweeps preserve
the exact span. The program checks the rank-five colour space on all
90 orders and the following identities on every pair of its ten
generating columns.

* Three simultaneous colour matches have one third of the probability
  of three even signs. The same factor applies when the three pairs
  must each be adjacent.
* Where the final two seats are positive, their equality has half
  the probability of their even sign. The overall hit effect is
  therefore bounded by 1/2.

For a complete split into alternating triples on ordered positive
ranks 123 and 456, subtract the eight possible discounts from 4.55,
the calibrated price floor on the remaining lines. Use 10⁻⁴ price error
and 5 × 10⁻⁶ projection error. The minimum resulting bound over the
offsets is 4.42306116 to eight decimals. For isolated sides allow
10⁻⁶ per side. The fourth joined price lies below the cheapest divided
price by more than .20 and the fifth above it by more than .01.
These prices use the [specified generator](../../../model/candidate_laws/reciprocal_seam_v5/SPEC.md#release-and-detection)
in radians per sweep. No dissociation work is assigned to them.

The optional 3.039 ceiling must include all errors, including delay bias
if using random delays. The first two price bounds limit leakage r
outside the two lowest lines to less than .04. For a rate bounded by c
with two-line floor p the replay checks the positive-root lower bound
(√((1−r)p)−√(r(c−p)))² by exact rational inequalities. For split it uses
the complementary event. These inferences assume the signed sector.

**Control.** Retain the full colour words of the two alternating triples
on a neutral 6+4 split. Start just after A, evolve B,C,D,A three times
without intermediate readings. At each layer pay all nine squared cuts
once at 1/108. For each active unequal pair remove its old link phase
and apply the exponential of its two-order matrix with exchange π/4.
Disjoint swaps leave one another's cuts unchanged. The independently
calculated lag-twelve hit rate agrees within 10⁻⁹ and the norm within
10⁻¹¹. This one rate can be reproduced by mixing two low lines.
The shorter-lag limit uses the supplied 720-layout compression with
10⁻⁵ error. All rates are calculated probabilities. Sampling errors
would have to be budgeted separately.
