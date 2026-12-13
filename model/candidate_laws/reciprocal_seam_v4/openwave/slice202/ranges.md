# What seven receivers can infer from the same home reports

One origin can supply seven copies of the same initial load. Its seven arrivals are **different local events**. We can test which report a receiver adds, through which supplier and when, without assuming a universal time or assigning that origin a position in a chart.

[Seven-way result](ranges.json) · [Dimension test](ranges_space.md) · [Reader](ranges.py) · [Independent controls](ranges_test.py) · [Acquisition](peers.cpp) · [Packaging](peers.py)

## What the seven records show

The certified prefixes contain **86,526 commits**, including seven homes. The reconstructed dependency order has 2,910,648,918 comparable and 832,682,157 incomparable pairs. The seven journals agree on the initial loads of 152,773,440 common origins. Excluding the seven home exchanges leaves 152,773,433 predictions. Every central arrival and supplier matches the three other journals. Reversing slot priority changes 97,083,335 suppliers without changing a single arrival count.

| Observer 0 ticks with shared external arrivals | Origins | Tied earliest suppliers at centre | B count minus central count | Direct range interval |
|---|---:|---:|---:|---:|
| 2–4,651 | 31,543,826 | 17,505,952 | −3,726 to +3,726 | 3,726–3,728 |
| 4,652–9,302 | 73,998,974 | 41,283,882 | −3,716 to +3,726 | 3,726–5,588 |
| 9,303–13,952 | 47,230,633 | 38,293,501 | −3,716 to +934 | 3,716–14,890 |

The central and B reception commits for **every external shared origin** are incomparable. Their direct range is 3,728 counts while every absolute difference above is smaller. Observer 0 receives both 1565594274 and 1452827031 at count 3,728. B receives the first at 2 and the second at 7,454. No function of the central count alone can predict both B arrivals within an error smaller than 3,726 ticks. At B all external reports but one use slot 0. One uses slot 1 and none uses slot 2. The supplied B test therefore has little variety in these data. The synthetic control changes an arrival's winner to make it fail.

Pooling all external arrivals leaves the direct interval at 3,726–3,728. None of the three count budgets below closes that interval. **One additional panel report suffices.** B receives 1565594275 at count one and observer 0 receives it at 3,729. Their difference raises the lower bound to 3,728, meeting the upper bound from external origin 1565540352, received at 3,232 and 496. Both direct exchanges independently confirm 3,728. This illustrates the value of selecting a discriminating report alongside accumulating ticks.

The [dimension comparison](ranges_space.md) gives a second example. Within an exact stationary flat description with arbitrary positive constant tick sizes and clock origins, the seven histories by themselves require two spatial dimensions. Adding one identified home report raises the minimum to three on that subset. A second report rules out extending the displayed three-dimensional placement unchanged. A [separate pair of reports](ranges_limit.md) excludes a single stationary flat representation of the expanded order in **any** spatial dimension.

## Which records are compared?

The seven receivers in order are observer 0 (offset 1597151118), its three suppliers in slot order (1597151106, 1597151119, 1597151113), receiver B (1565594273) and B's suppliers in slots 0 and 1 (1565594284, 1565594275). These offsets identify origins against the run's common native address base. They carry no direction or distance here.

Write tᵢ(x) for the number of productive local record ticks from i's home record to i's first receipt of the initial report from x. Each receiver's home record is zero on that clock. Under the registered previous-version union, the [observer shell theorem](../../../../../Lean/Geometry/ObserverReceiptShells.lean) identifies first receipt at r with shortest enrolled distance r. See [Synchronization without a global clock](../../../../../paper/screen_microphysics_and_observer_synchronization.tex) and the [spacetime paper's observer construction](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex). Every productive comparison here commits a local record. No wall time or repair conflict rank enters. A report dates receipt of an initialized reading. It carries no timestamp for a subsequent strict write.

The corrected traversal accepts mutually enrolled contacts, the quiet and strict statuses of the [primary](../../../reciprocal_seam/coupled/coupled_run.cpp). An initial reader used one-sided offers and failed reciprocity. Those outputs are excluded. The traversal retains only complete shells before the first reachable halo. Each shortest path to those origins stays inside the certified domain. Arrival counts and the first native supplier among ties can therefore be computed independently from each receiver. This uses the primary shared by v3 and v4. These receipts do not test post-release motion.

## The full dependency order on seven histories

Let Dᵢⱼ be receiver j's first receipt of i's home record. Check the reverse receipt and require exact equality. For two distinct receivers the [registered recursion](../../../reciprocal_seam/SPEC.md) gives the following implication in both directions.

    Commit (i,s) is a strict dependency ancestor of (j,t)   ⇔   t−s ≥ Dᵢⱼ.

Every comparison reads its own preceding record and the preceding record of each enrolled neighbour. One step backwards reduces the local count by one and changes the receiver by at most one enrolled hop. This proves necessity. Conversely follow a shortest enrolled path backwards and use local predecessors for any remaining steps. After ℓ steps, distance to the first halo is at least the original halo distance minus ℓ, which exceeds t−ℓ. Thus every intermediate version used is available and unsealed on this certified past cone. A shortest route to the halo has a nonempty shell at each intervening count. The intermediary may seal before t on its own clock or be dispatched earlier in wall time. Neither can erase its immutable version t−ℓ, which predates that seal. This proves sufficiency. Off-panel intermediaries count. Each receiver's own strict order is s < t.

For prefix depths Hᵢ and Hⱼ, put k = Hⱼ−Dᵢⱼ and m = min(Hᵢ,k). There are zero such pairs when k < 0, otherwise (m+1)(k+1) − m(m+1)/2. Each diagonal contributes Hᵢ(Hᵢ+1)/2. These formulas reconstruct the order on the seven sets of journal commits, counting the initial home records. Combinations of two events minus this sum give the incomparable pairs. The independent test propagates complete predecessor sets on a small graph and restricts them to seven receivers only after propagation.

For an origin x common to observer 0 and B, the triangle bound gives |t_B(x)−t₀(x)| ≤ D₀B. Thus the two **reception commits** are comparable exactly at equality. The sign specifies the earlier dependency. All smaller differences give incomparable commits even though both carry the same report. This order is about which previous records a comparison reads. An independently selected winning supplier for a particular origin need not traverse every dependency. These counts do not order strict writes or assign synchronized physical times.

## Three checks on the common history

Use the exact intersection of the seven certified prefixes, comparing by native origin and checking the same load. Verify all 49 direct exchanges in both the compressed journals and the exchange table, then exclude all seven panel origins from the following comparisons. Let a = t₀(x) and b = t_B(x). Split the observations by floor(3(a−1)/H) where H is observer 0's last certified productive tick. The three groups refer only to observer 0. Shared coverage can thin near a boundary.

1. **Predict the central report.** Apply one plus the least of the three supplier arrival counts, taking the first minimizing slot. This predicts a, slot and initial load with observer 0's entry reserved for comparison. Reverse the slot order as a control. It changes every tied winner, preserving arrival count and load. At B only two suppliers are on the panel. If their minimum is u, then b ≤ u+1. Given b, slot 2 must win exactly when b ≤ u. Otherwise the earlier of the two supplied records wins with slot 0 first on ties. This second check uses B's arrival and predicts its supplier only.
2. **Bound the direct exchange from other origins.** The shell theorem and concatenation of enrolled paths imply |a−b| ≤ D ≤ a+b for the direct range D between observer 0 and B. Take the maximum lower bound and minimum upper bound separately in each group and jointly. This uses no direct exchange value. Check the resulting interval against the withheld D in both directions. A collapsed interval identifies the range in record counts. The reader also checks the triangle inequalities for all other pairs.
3. **Test whether one arrival identifies the other.** At each a compute the full spread of b over common external origins. Half the greatest spread is the exact minimum possible worst error of a real-valued predictor b = f(a) on these data. Any single prediction misses one extreme by at least that much. The midpoint of the two extremes at every a attains the bound. The receipt gives both origins attaining it, choosing the first occurrence on ties. A nonzero bound excludes conversion by the first arrival count alone. It leaves comparison of clocks on the **same events** untouched, as required by [the calibrated clock comparison](../../../../../Lean/Time/ClockComparison.lean).

## How many ticks are needed?

For each external origin x set L(x) = |a−b| and U(x) = a+b. A triangle bound can pin D exactly only when some report reaches L(x) = D and another reaches U(x) = D. The first report must be beyond one receiver along a shortest route, the second between the receivers on a shortest route. Their identities can differ. Neither can be the home report of a panel receiver.

At each integer cutoff h take the largest L and smallest U available under each of three restrictions. Retrospectively limit observer 0 alone to a ≤ h. Next also require b ≤ h. Finally require all seven first receipts by h **on each receiver's own clock**. In all cases retain only origins in the full seven-way intersection. The receipt gives the first h at which the bounds coincide and their values one count earlier. It returns null if they never meet in that domain. The bounds tighten monotonically as more reports become available. These are count budgets for pooling already acquired histories. They supply no common instant or communication cost for gathering the records.

A necessary lower limit for the two-receiver and seven-receiver budgets follows immediately. Since a,b ≥ 1 for external origins, |a−b| = D requires max(a,b) ≥ D+1. For the first budget alone the necessary bound is a ≥ 2 because all three of observer 0's suppliers are excluded. The result describes the first possible inference **using these inequalities and this selection**. Reading a direct enrolled exchange instead, using additional premises or using origins outside this intersection can change the required count.

## What a distance fit would have to respect

If the three suppliers of observer 0 are at pairwise ranges two, the journal order excludes any exact flat one-space, one-time Minkowski representation. At any count shared by all four, the four commits are mutually incomparable. Each supplier's next commit has just itself and the centre among those four predecessors. In a flat 1+1 causal description one null coordinate increases and the other decreases along an antichain sorted by the first. The causal past of another event cuts out a contiguous interval in that order. The centre would have to be adjacent to three different entries, an impossibility. This repeats the [finite antichain comparison](../../../reciprocal_seam/observer_tests/causality/order_geometry.py) at each count with all required next commits. It gives no choice between two and three spatial dimensions.

Under that same pairwise condition, the four receiver ranges alone exclude identifying every count exactly with a straight Euclidean distance in any dimension. For three vectors uᵢ from a common centre, the sum of squared pair separations equals 3Σ‖uᵢ‖² − ‖Σuᵢ‖². Allowing additive error e per distance would require 3(2−e)² ≤ 9(1+e)² for e below two, hence e ≥ (2−√3)/(1+√3). This local comparison does not constrain a coarse metric after independent calibration.

A tie at the centre between two such suppliers additionally excludes exact distances along a tree for that quadruple. For the centre, the two suppliers and origin x, the three sums of distances between disjoint pairs are a+2, a and a. A tree has equal largest two sums, since cutting the internal segment of the four-leaf subtree separates two pairs and each cross-pair sum traverses that segment twice. Errors strictly below half a count per distance cannot remove the gap. Neither exclusion selects a continuum geometry, a limiting signal velocity or a physical light cone. A calibrated round trip and an angular or bearing comparison would supply different information.

## Replay

Release `20261203-electric-seams-v1`, Level 202 radius 13,952, halo 96, seed `2026120202`. The run manifest SHA-256 is `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`. Its central journal and central receipt match the digests in [the output](ranges.json). The additional seven-history acquisition is bound separately by its own `histories.json` SHA-256 `493b284ebd8292f2be115a24708e83f70988ed3fd9787c61add325940cb312cd`.

Use Python 3.11 or later from the RER root. The input directory must contain the seven packed journals named by offset, `histories.json` and `exchanges.json`. Point `central` to the independently generated `level202-central.json`. Require the same seed, home, address base, supplier identities, certified halo cutoff and match through the earlier 7,904-count prefix. The reader requires identical SHA-256 digests for both packed and decoded central journals, recomputes those digests for all seven receivers, replays direct receipts and intersects the sorted streams in bounded blocks. A successful output confirms every constraint checked above. The tests build a separate finite graph using all-pairs distances, change a tie winner, change B's supplier, alter an initial load, damage hashed input files and compare uneven stream boundaries against a set intersection.

    m=model.candidate_laws.reciprocal_seam_v4.openwave.slice202
    .venv/bin/python -B -W error -m "$m.ranges" "$folder" --central "$central" --output "$out"
    .venv/bin/python -B -W error -m pytest -p no:cacheprovider -q -o consider_namespace_packages=true --pyargs "$m.ranges_test"
