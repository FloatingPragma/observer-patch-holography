# Can different weights make the journal count four-volume?

**On each of four settled Level 2 Spindle spheres, every nonnegative weighting of the active commitments fails a two-scale test.** At least one interval misses the flat four-dimensional volume prediction by more than one sixth. The test allows a different weight at every home and every version. It allows adjacent clock intervals to differ by up to a factor of two. The matched Loom controls have the same obstruction.

This tests a particular identification of clock, order and volume. A holographic decoder could assign different regions to the records. The result gives no dimension for such a reconstruction. The final law remains open.

[Readings](measured.json) · [Integer calculation](certificate.py) · [Independent check](test_counted.py) · [Growing spheres](REFINEMENT.md)

**What if the unit is a comparison?** A [count of first arrivals](PAIRS.md) escapes the single-event bound and passes at all 320 homes at 24 gaps. It fails at longer intervals and at distant endpoints. In an ideal flat 2+1 chart, counting null pairs already gives a fourth power. That scaling alone cannot establish a third spatial direction.

**Can a different clock fix those counts?** On [five successive intervals](MIXTURES.md), even allowing the duration of each interval to vary freely fails for fixed nonnegative mixtures of events, local pairs and first arrivals. This second test permits separate gains per centre or per source.

**What if the gain depends on both homes?** [How far the senders must be](LOCALITY.md) gives sharp shares on the same 40 gaps and a finite diameter obstruction on L2-6093.

## 1 · Substrate

The [earlier count](../../unison_loom/DIAMONDS.md) tested equal weights. Here the question is whether any one allocation of volume to events could work. In particular a home may represent many effective sites. They can have unequal volumes. If all those sites enter exactly the intervals containing that home event, their contributions add to one weight.

Use the four complete Level 2 histories L2-6093, L2-7093, L2-8093 and L2-9093 of [Spindle](../manifest.json) and the [Loom controls](../../unison_loom/manifest.json). Receivers 0 and 319 each receive the active record. Verify their receipts and [rebuild the active commitments](../../unison_loom/journal_range.py) from the packets. Each update reads its own previous commitment and those of three neighbours. Include silent updates. The order here is ancestry under these imports alone. Neither a detector trigger nor the eventual arrival of a copy adds another event.

| Preparation | Active writes | First tested version | Last tested version |
| --- | ---: | ---: | ---: |
| L2-6093 | 165 | 1 | 41 |
| L2-7093 | 87 | 1 | 41 |
| L2-8093 | 66 | 1 | 41 |
| L2-9093 | 44 | 1 | 41 |

Every history gives the same parent table. The receipts and the two manifest SHA-256 values are in the [record](measured.json). These are repeated checks of one layout. They give no independent statistical trials of the geometry.

## 2a · Observer measurements

For centre $i$ and offset $s$ from the first active version, form the open interval between the commitments at $i$ with offsets $s$ and $s+k$. Keep each commitment strictly between the two in the import order, once. For example, on home 0 the intervals of 8 and 16 gaps contain 93 and 571 events. Across the 320 homes the ranges are 93–97 and 571–615. An offset labels a record on its own journal. No simultaneous physical time or time per gap enters this count.

For every start $s=0,\ldots,24$ compare the interval of 16 gaps with its two successive halves of 8. This gives 8,000 comparisons within each delivery. The middle commitment is inside the long interval and outside both short ones. The long interval also contains events incomparable with the middle commitment.

## 2b · Shared evidence

Test these three assumptions together.

1. An event $e$ carries a weight $w_e\ge0$ shared across all overlapping intervals. We allow it to depend on the entire record. The volume $V$ of an interval is the sum of its weights.
2. At each centre the positive elapsed times $a,b$ of the two short intervals add to the long time. Assume $1/2\le b/a\le2$. The clocks at different centres need no relative calibration.
3. For each comparison the three volumes approximate $C a^4,C b^4,C(a+b)^4$ within a common relative tolerance $\epsilon$ of the corresponding targets. Even the positive factor $C$ may vary between comparisons. This is the flat diamond prediction on a line at rest in the [count theorem](../../../../flagship/from_observer_consensus_to_standard_physics.tex#L1202-L1218). The approximation and the applicability of the line at rest are hypotheses.

The [proper time theorem](../../../../Lean/Time/ProperTimeCalibration.lean) assumes a compatible chart and a unit timelike history. The [count clock lemmas](../../../../Lean/Time/SourceCountClock.lean) transfer supplied volume bounds to clock bounds. Neither supplies these three assumptions for the journal.

### Lower bound required by the clock

Write $H$ for the long volume and $J$ for the sum of the two short volumes. The ratio $(1+r)^4/(1+r^4)$ increases up to $r=1$ and decreases afterwards, since the derivative has the sign of $1-r^3$. Its minimum on the allowed interval is $81/17$. Therefore for $\epsilon\le1/6$ each comparison has $J>0$ and requires
$$
 H\ \ge\ \frac{1-\epsilon}{1+\epsilon}\frac{81}{17}J
 \ \ge\ \frac{405}{119}J .
$$

### Upper bound from the actual imports

Sum the comparisons over every centre and start. Multiply both sides at start $s$ by the same positive integer $u_s$. For starts 0 through 12 use
$$
 (200,200,200,200,200,291,374,344,343,291,393,401,372)
$$
and reflect about 12 for the remaining starts. These coefficients were chosen by exploring the layout and rounding a feasible linear inequality solution. They are multipliers of inequalities, independent of the unknown event weights. This is a deterministic check on the layout, with no sampling claim or claim of optimality.

Let $h_e,j_e$ count the resulting occurrences of event $e$ on the long and short sides, including these multipliers. Both vanish at the outermost tips. At each of the 12,480 other events the [calculation](certificate.py) finds $j_e>0$ and
$$
 \max_e \frac{h_e}{j_e}=\frac{132891}{39079}<\frac{405}{119}.
$$
The integer difference after cross multiplication is 12,966. Multiplying each column by $w_e\ge0$ and adding contradicts the required lower bound. No search over weights, floating point fit or assumption about their distribution is needed.

To reproduce the columns, let $d(i,x)$ count the fewest imports from $i$ to $x$ on the reciprocal parent graph. For an interior offset $t$ in a gap of length $k$, include $x$ exactly when $d(i,x)\le\min(t,k-t)$. Self imports fill any unused steps. Count the eligible centres, set both tip counts to zero and convolve with $u$. The [second implementation](test_counted.py) propagates sets forward and backward, intersects them and accumulates every event directly.

More generally, with $R=132891/39079$ and minimum clock ratio factor $G$, the relative error somewhere must be at least $(G-R)/(G+R)$. This gives 16.70 percent rounded down for $G=81/17$ and 40.34 percent rounded down for equal halves ($G=8$).

### How much would a different decoder have to supply?

Suppose a decoder keeps an arbitrary nonnegative contribution from the parent intervals and adds nonnegative volume with different membership. Let $H_*,J_*$ be its totals over the same centres and starts with the same multipliers. The retained part obeys $H_{\rm parent}\le R J_{\rm parent}\le R J_*$. If the decoder meets the target with $H_*\ge qJ_*$, the part outside this description must therefore supply at least $1-R/q$ of $H_*$. Here $q=G(1-\epsilon)/(1+\epsilon)$.

| Clock assumption | Exact target | Relative tolerance of one sixth |
| --- | ---: | ---: |
| Equal successive durations | 57.49% | 40.48% |
| Duration ratio from one half to two | 28.62% | 0.08% |

These are lower bounds rounded down. They concern the weighted sum of long interval volumes, which counts overlaps repeatedly. They give no fraction of independent events or physical space. With the larger drift and error allowances the last bound is very small. A decoder that changes the clocks or discards these centres needs its own test.

### What can still work?

A cubic comparison passes this particular tolerance. Take unit weights, equal short times and short and long targets 84 and 672. Both observed ranges lie within one sixth of those targets. This control uses the observed ranges to choose the scale. It establishes feasibility alone. On the Level 3 parent graph the same multipliers fail the one-sixth exclusion, as the [structural control](test_counted.py) checks. That calculation uses no Level 3 measurements.

This result leaves open curved diamonds outside the tolerance, much less regular clock increments, restricted families of centres and a different causal order for reconstructed bulk regions. A proposed depth measurement can evade this obstruction if two regions read from a single commitment belong to different intervals. A rule that merely assigns a larger multiplicity to that commitment cannot.

## Replay

From the repository root with its model dependencies installed, use the archived packets already included.

~~~sh
python -B -m model.candidate_laws.unison_spindle.counted_time.certificate
python -B -m pytest -q model/candidate_laws/unison_spindle/counted_time
~~~
