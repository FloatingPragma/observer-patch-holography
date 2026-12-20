# Audit and replay of the 794 comparison

[Results](README.md) · [Settlement manifest](../compass/view/manifest.json) ·
[Receiver receipts](../unique_return/view/receipt.json) ·
[Meter receipt](view/receipt.json) · [Tests](test_flux.py)

## Scope and order of the tests

All four plans concern the same settled L3-1573003 history. The
[returns](../unique_return/README.md) and the choice of 794 were
already known. The plans were recorded successively in the following
commits. Later comparisons use the earlier findings.

| Plan | Commit | Input allowed to the estimator |
|---|---|---|
| [Blind pair](PLAN.md) | `83324b5b4` | Mesh, initial loads, one source of each sign, alternating opening means |
| [Mobile](FOLLOWUP.md) | `cc496b1bc` | Same, plus an assumed spreading model |
| [Inversion](ORDER_PLAN.md) | `311492219` | Persistent pair, mesh, ballots, next orders and optionally 794's words |
| [One bit](BIT_PLAN.md) | `d725e9482` | Count at 366, mesh, ballots, next orders and a specified orientation at 631 |

An order list is a measured
response to the loads and prior closing meters. Supplying it gives
access to information about the sources even with the numerical scores
withheld. The one-bit reader uses **all homes' lists** and a known
anchor. The one bit is only the orientation input. The full-word control
has more input. None of these comparisons is an experiment in live
delivery to a single local detector.

## 1 · Why the finite identification is sound

The [original ballots](../../unison/candidate.py) sort edges by the
larger ballot and then the smaller, both descending. At a fixed home
this is descending peer ballot. For the smaller-rank-first convention
in [Order.lean](Order.lean), use $r=1279-\text{ballot}$. When writing
the score from the larger-address endpoint, negate both the load
difference and the meter. This leaves the edge score invariant.

For a candidate pair there are at most six distinct incident edges.
All others score zero. On each unlike edge a freely chosen real
closing can realize any real score. Collect the local inequalities
$s_a\ge s_b$ for adjacent appointments in reported order, with strict
inequality whenever a tie would put $b$ first. Contract all unchanged
edges to a single zero node. A directed cycle containing a strict step
is impossible. Conversely, collapse the strongly connected components
and assign decreasing distinct values along a topological order,
shifting the zero component to zero. This realizes all constraints.
An unlike edge in the zero component forces a zero tie. Other edges
can all avoid zero. This is feasibility of **one order slice** with
arbitrary real closings.

The [route filter](order.py) permits all single-sign movements along
successive contacts in one write. The product of the two reachability
sets can admit incompatible simultaneous moves. Likewise, the real
closings allowed by [the score test](bit.py) need not come from one
joint history. Relaxing both constraints keeps every actual movement.
At a singleton close the retained pair is therefore the actual pair,
conditional on the supplied hypotheses. Ambiguity of this filter alone
does not prove the existence of two full histories.

Lean proves inversion coverage, retention under forward and backward
filtering, conditional identification from a singleton and sign
symmetry for symmetric steps. It assumes the instrument and transition
hypotheses. The file does not certify the archive, the Python
implementation or the 916 and 980 numerical counts.

### Separate numerical checks on the same data

* We checked the source file hashes, reconstructed edge incidence from
  shared face sides, and sorted the three appointments at each home
  using the original closing meters, loads and ballots. All 1,034 ×
  1,280 lists matched. Recomputing the divergence from endpoint means
  agreed to $1.78\times10^{-15}$ in maximum absolute error.
* At least two adjacent inversions occurred across the sphere on
  every list from 367 through 1400. At 631 the local words were
  (40, 40, 52). The last word gives $\lfloor 52/3\rfloor\bmod 3=2$,
  orienting the unordered pair {554, 794}.
* The minimum distance from either meter threshold $\pm 1/2$ over
  all closings 366–1399 was $8.54\times10^{-8}$. The minimum absolute
  score among 6,204 unlike contacts was $5.58\times10^{-4}$. The
  [export](packet.py) checks the stronger all-edge threshold exclusion
  on each delivery. The portable receipt carries that assertion.
  To verify it directly, repeat the export from the full archive.
* A separate calculation replaced strict inequalities by unit gaps
  and relaxed lower bounds from −8 with zero fixed. Reversing edges
  gives upper bounds. Seven nodes suffice, so integer levels in
  [−8, 8] can realize any feasible ordering. An edge with both bounds
  zero necessarily ties. For movement, propagate the earliest slot at
  which each home can be reached, trying every later exit there.
  This reproduced every candidate-set size histogram for the forward
  and two-direction bit filters. Both included the recorded pair at
  every close. Signed counts were 607/879 with inversions, 643/916
  with score feasibility and 715/980 excluding zero ties.

## 2a · Electrical comparison

Write $L=DD^\top$, $G=L^+$, $y$ for the measured divergence of the
next opening means and $q_0$ for initial loads minus one. Under the
[calibration](../passage/PHASE.md), $y+q_0$ has mean $q_t$ and
covariance $3L$. The common opening error is independent of the contrast
and closing errors in the supplied ideal Gaussian instrument. This
independence is conditional on the preparation and recorded motion.
The reported standard errors cover meter noise under that instrument.
They do not account for choosing a law, observer or comparison.

For a candidate $q=e_i-e_j$ held for $m$ observations, use

$$
\ell(i,j)=\frac{q^\top G\sum_t(y_t+q_0)-m q^\top Gq/2}{3}.
$$

This is the log likelihood relative to zero pair. A separate solve
grounded home 0 instead of taking a pseudoinverse. All 13 selected
pairs and the fixed pair (1256, 596) agreed. No block tied. The
smallest lead over the next pair was only 0.0102 natural log units.
The independent test gain was 0.06089 ± 0.08428. As an exploratory
check after seeing the result, a uniform prior on all ordered
distinct pairs gave a predictive log score of +4.03 against zero.
We summed the following quantity over blocks, with both sums over
candidate pairs.

$$
\log\sum\exp(\ell_{train}+\ell_{test})-\log\sum\exp(\ell_{train}).
$$

This reused the split and motivated the [mobile comparison](FOLLOWUP.md).

For the order-derived paths time-center both the predicted potential
$u$ and the divergence $y$ within the selected interval and subset.
The fitted gain and conditional standard error are

$$
\hat g=\frac{\sum_t u_t^\top y_t}{\sum_t u_t^\top L u_t},
\qquad
\mathrm{se}=\sqrt{\frac{3}{\sum_t u_t^\top L u_t}}.
$$

The two-kernel comparison first projects out the other potential
using this same $L$ inner product. It tests one particular softened
inverse-chord kernel against the graph Green response.

## Replay

From the repository root, use the [Thread environment](../REPLAY.md).
The portable test recomputes the four reports against their JSON
files, including [the 417 cyclic rivals](result.json). It checks
hash rejection, adjacent movement, sign reversal and the distinction
between forward and smoothed forecasts.

The corrected synthetic timing control shifts only the double, keeping
the vacancy fixed as in the original plan. A second check on the actual
delivery converts the measured divergence back to its longitudinal
edge component. It recomputes squared residual differences edge by
edge for shifts 1, 49, 209 and 417, verifying both the log advantages
and the predicted error variances. This checks the score calculation
on the same data.

~~~sh
set -e
p=model.candidate_laws.unison_thread
d=model/candidate_laws/unison_thread/seat_flux
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
python -m pytest -q "$d/test_flux.py"
(cd Lean && lake env lean "../$d/Order.lean")
~~~

For a complete new run use the pinned sibling Collider checkout in
the [Compass instructions](../compass/REPLAY.md). If the archive
already exists, set `full` to its path and skip the run line. The
export checks all three sealed deliveries against the earlier
[orders and words](../ranging/packet.py) and [signs](../unique_return/packet.py).
The two comparisons below check the measured payload and its receipt.

~~~sh
work=$(mktemp -d)
full="$work/full"
python -m "$p.compass.archive" run ../large-defect-collider "$full"
python -m "$p.seat_flux.packet" "$full" "$work/view"
cmp "$work/view/openings.npz" "$d/view/openings.npz"
cmp "$work/view/receipt.json" "$d/view/receipt.json"
~~~
