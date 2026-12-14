# Does expansion account for the order of the Level 202 receipts?

**No nondecreasing scale factor makes these journal dependencies exactly the light-cone order of fixed comoving receivers in spatially flat FLRW.** Only observer 0 needs equal proper durations per record. The other clocks can run at arbitrary positive rates and start at arbitrary epochs. The obstruction uses the order of two reports at four receivers. Allowing one additional causal relation suffices for the seven histories and those two home events in three spatial dimensions, both for a static example and for a strictly expanding example.

**[Two of the timing brackets](scale_window.md)** give an upper limit on growth between interior counts without assuming a constant rate.

A [static de Sitter comparison](optical_patch.md) tests the same four receivers and two reports using the relation between angular spread and station clock rate.

This tests a proposed decoding of the records. It leaves gravitational expansion of the effective universe undecided. A physical light path might connect events without a journal dependency. The late observers need not follow the specified comoving worldlines. No equality between the productive clock and a proper clock is assumed outside this test.

[Receipts](expansion.json) · [Bounds](expansion.py) · [Independent tests](test_expansion.py) · [Seven journals](../slice202/ranges.md) · [Stationary comparison on different reports](../slice202/ranges_limit.md)

## The observations

Use the protected primary of registered Reciprocal Seam v4. Release `20261203-electric-seams-v1`, Level 202 radius 13,952, halo 96, seed 2026120202, run manifest SHA-256 `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`. Observer 0 is C at 1597151118. N₁ is 1597151106, N₃ is 1597151113 and B is 1565594273. Each starts counting at its own initial home record. A receipt gives an initial load and origin. No timestamp of a later repair is required.

| Home event | C | N₁ | N₃ | B |
|---|---:|---:|---:|---:|
| R at 1548243015 | 2939 | 2938 | 2938 | 6665 |
| S at 1451666023 | 2938 | 2937 | 2939 | 6556 |

The origin pair was selected after examining the histories. At **the same N₃ record 2938**, R has reached N₃ before C while S has reached C before N₃. N₁ has S one count earlier. This removes the need to estimate N₃'s drift between two observations.

The [Collider volume view](https://ldc.floatingpragma.ai/v4/?replay=slice-far&view=volume) uses a [central export](https://github.com/muellerberndt/large-defect-collider/blob/2b49ce0bbc24de6b4a177506fdb7e5b152b29487/docs/LSS/data/reciprocal_seam_v4/player/central.json) of this same journal. Its 284,099,809 origins include 273,405 reports in the bin from 2912 to 2943 alone, including both R and S. The display of that bin loses their order. Its growth describes access to reports. Counting those reports cannot distinguish an increasing physical separation from the arrival of more information at a stationary receiver.

By the [previous-version rule](../../SPEC.md#protected-records) and the [receipt-shell theorem](../../../../../Lean/Geometry/ObserverReceiptShells.lean), a receiver's commit at index i precedes another's at j precisely when j−i reaches their measured threshold, on the covered prefixes. This criterion uses the full dependency order, including consultations. C to B has threshold D = 3728. Each N is one from C and D−1 from B. First receipt of a home event gives its threshold. Observer 0's shell display by itself supplies neither elapsed proper time nor a distance.

## What the two long clock comparisons force

Use conformal time with unit coordinate signal speed. In a spatially flat FLRW description the line element is a²(η)(−dη²+dx·dx). A comoving observer has dτ = a dη. Hence equal proper intervals at C and nondecreasing positive a imply nonincreasing conformal intervals. The proof needs just this last inequality at C. Give the other receivers arbitrary increasing time lists. Give the two home events arbitrary positions and times. No common time origin is required. The comparison uses unrestricted Euclidean comoving space and exact causal cones.

Set C at the spatial origin, its home event at time zero and B at D e with e a unit vector, choosing the conformal length unit by this last distance. Let T(j) be C's time and cⱼ = T(j)−T(j−1).

* B(3727) is incomparable with both C(0) and C(7454). Thus T(7454) < 7456.
* C(6496) precedes B(10224), which precedes C(13952). Thus T(13952)−T(6496) ≥ 7456.

The latter interval has mean increment at least one. Its first 958 increments therefore sum to at least 958 and every earlier increment is at least one. Consequently T(6496) < 6498. For 2000 ≤ j ≤ 6496,

    1 ≤ cⱼ < 1 + 2/j ≤ 1.001 = M.

Indeed the first j increments sum to at least j cⱼ, and the rest through 6496 each contribute at least one. These bounds concern the proposed conformal decoding. They set no duration in seconds.

## Two directions and one joint clock comparison

Write r f for a home event's position, with f unit, t for its time, s for its distance to B, and a,b for its C and B arrival indices. Its incomparability with C(0) gives t < r. Its arrival at C gives T(a−1) < t+r ≤ T(a), hence r > (a−1)/2. C(b−1−D) precedes B(b−1), a record that lacks the home event. Therefore

    0 ≤ D−(s−r) < T(a)−T(b−1−D) ≤ M (a−b+1+D).
    ‖e+f‖² = [D−(s−r)] [2r+D+(s−r)] / (Dr)
            < 2 M (a−b+1+D) [1/D + 2/(a−1)].

The last time spans are 3 and 111 counts. Thus ‖e+f_R‖ < .076. Write f_S = −λe+w, w perpendicular to e. The second bound gives 0 ≤ 1−λ < .1055 and ‖w‖ < .448 using ‖w‖² = 1−λ².

Put n = 2938. Let u,v be the positions of N₁,N₃ with lengths P,Q. Denote by α the time of N₁(n−1) minus T(n−1), and by β the time of N₃(n) minus T(n). C's two adjacent records bracket each supplier's record, giving

    P,Q ≤ M,       α ≤ cₙ−P,       β ≥ Q−cₙ.

N₁(n−1) precedes B(n−1+D−1), with which C(n−1) is incomparable. Thus e·u ≥ D−‖De−u‖ > α. R precedes N₃(n) and misses C(n), giving −f_R·v < β and so e·v < β+.076Q.

S misses N₃(n) but reaches N₁(n−1). Its travel distance to v must exceed that to u by more than cₙ+β−α. A lower bound to u is r−f_S·u. An upper bound to v is r−f_S·v + Q²/[2(r−Q)], by resolving the perpendicular part and rationalizing. The correction is below .001. Combining gives

    cₙ + β−α < λ(e·v−e·u) + .448(P+Q) + .001,
    1 ≤ cₙ < .106(2M−P−Q) + .076Q + .448(P+Q) + .001
             ≤ .972 M + .001 < .974.

Both coefficients of P and Q after collection are positive. This contradiction holds in any spatial dimension. It concerns exact comparisons of the supplied record indices.

## Sensitivity to clock calibration

Allow each earlier C increment to be at least κ = .995 times each later increment. This includes a nondecreasing scale factor with the shortest proper interval at least .995 of the longest. Each of the first 6496 increments is then at least κ by comparison with the later mean. The first 958 of the later interval average at least κ as well, by comparing their mean with the remaining suffix. Thus for the indices used in the angular bounds,

    κ j cⱼ + κ(7454−j) ≤ T(7454) < 7456,
    κ ≤ cⱼ < 1 + (7456/κ−7454)/j < 1.014  for 2827 ≤ j ≤ 6496.

Using r > κ(a−1)/2 and M = 1.014 gives .0762, .1073 and .4506 in place of .076, .106 and .448, with the same .001 parallax allowance. Both coefficients remain positive. This would require .995 ≤ cₙ < (.0762 + 2 × .4506) × 1.014 + .001 < .993. The contradiction survives this drift.

**The two B brackets alone** constrain exponential expansion under equal proper increments at C. For a positive exponent h per C count the conformal interval is proportional to the integral of exp(−hx). The second bracket must exceed the first. Decreasing integrand averages give

    exp(6496 h) < [1−exp(−7456 h)] / [1−exp(−7454 h)] ≤ 7456/7454.

Hence h < 2/(7454 × 6496) < 4.14 × 10⁻⁸. Adding the direction records excludes even h = 0 on this exact decoding. The two-bracket limit has no independent physical time calibration.

## How much slack changes the result?

The [integer positions](expansion.py) put all seven receivers and the two home events in three spatial dimensions. For this existence example choose equal proper increments, all home epochs zero and a(τ) = exp(hτ) with 0 ≤ h ≤ 5×10⁻¹¹ per such increment. The common choices are supplied for this control. Every conformal interval through count 13952 lies between (1−13952 h) and 1 times its proper interval. For each of the 21 receiver pairs and 14 home to receiver pairs, use the measured threshold d with the one exception below. The checked inequalities are

    d−1 < distance ≤ d (1−13952 × 5×10⁻¹¹).

All dependencies are preserved. Use d = 2938 for S to N₃. The single extra relation is S to N₃(2938), one count before its actual receipt. Both the static and the expanding control attain the minimum of one extra relation on these 86,528 events. Their exponents are examples, with no inference of a measured expansion rate.

The [v3 static route](../../../reciprocal_seam/openwave/row_28/static_cap/README.md) remains conditional on the measured or proved identification of a late observer's horizon area with the calibrated Level 202 census on the vacuum branch. Neither arrival at a screen edge nor growing numbers of reports supply this identification. The test here gives no bound on a physical Λ. A meaningful discriminator needs identified emissions at different ages, calibrated clocks and freely moving endpoints, or the horizon premise with its area calibration.

## Replay

From the repository root with the project environment active, run

```sh
python -m model.candidate_laws.reciprocal_seam_v4.openwave.row_28.expansion
python -m pytest -q -o consider_namespace_packages=true model/candidate_laws/reciprocal_seam_v4/openwave/row_28/test_expansion.py
```

The default replay checks the deposited receipts and rational bounds. Add `--folder PATH` to verify the seven journal hashes and extract the two origin rows directly from the directory containing `histories.json`. Add `--player ../large-defect-collider/docs/LSS/data/reciprocal_seam_v4/player/central.json` to check the pinned export, observer, journal hash, coverage, totals and joint bin. The tests also calculate first light arrivals from each possible emitting record for the two control exponents.
