# Can a single pair reconstruct the field contributions?

**Two disjoint pairs can each recover all eight observable coordinates with the incoming field hidden.** Each uses one yes-or-no question at eight different stopping times. A single randomized stop suffices for the total weight. Pooling just that weight would hide a change in conserved action.

[Recorded rates and inverse weights](pair_chart.json) · [Calculation](pair_chart.py) · [Independent propagation](test_pair_chart.py) · [Conserved action](../row_19/cut_correlation.md) · [Order from histories](history_cone.md)

## 2a · What one pair sees

Use [group 4077605815](../row_26/member_duration.md) from Level 202 radius 13,952, release `20261203-electric-seams-v1`. The receipt checks manifest SHA-256 `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07` and lists the six home offsets in order 0…5. The indices are local to this group. These are simulated follow-ups. Supply three lowers at 1,4,5, two uppers and a vacancy on 0,2,3, and a compensating exterior. The initial oriented fields on 02,45,01,24,35 are (f,f,−f,−f,−f). A launch selects f=0 or −1 classically. The placement and field can be correlated.

On fresh copies run A (02,45) then B (01,24,35) repeatedly, counting one continuing write on each home per layer including waits. Stop before the pair's next active contact. Count a yes when both homes are neutral **and** their joint exchange sign is odd. Apply (I−Swap)/2 inside that neutral answer, preserving the two possible placements. Count all launches. Nobody reads the earlier charges or which home has the vacancy.

For each f let ρ_f be the vacancy preparation weighted by that field's probability. The uniform placement s stays uniform over the neutral sites within each lower configuration. Every turn moving a lower carries the neutral slot with the same amplitude for every vacancy position. A neutral exchange fixes the uniform sum. The odd detector therefore kills s and its cross terms. Use the [two orthogonal difference modes](../row_26/response_ranges.md) Q and write

    K_f = Q† ρ_f Q = (m_f I + r_f·σ)/2,     X_f = (m_f,r_f).

The rate is k₀·X₀ + k₋·X₋. Obtain each row k at **known** f from the mixed pilot I/2 on Q and the positive eigenvectors of the three Pauli matrices. Their rates give k=(p,pₓ−p,pᵧ−p,p𝓏−p). Hide f on subsequent trials. No division by the success rate occurs.

| Pair | Stops in continuing writes | Smallest singular value | Error factor for eight entries | Factor for their four sums |
|---|---|---:|---:|---:|
| 02 | 2, 6, 12, 14, 18, 20, 28, 30 | .006237 | 253.94 | 64.24 |
| 45 | 4, 14, 16, 22, 60, 62, 78, 90 | .009849 | 176.95 | 94.15 |

The factors bound maximum coordinate error per unit of maximum rate error with exact pilots. For response matrix W, pilot error u changes each row by at most 14u in absolute sum. With test error e and b=‖W⁻¹‖∞, reconstruction error is at most b(e+14u)/(1−14bu) when 14bu<1. This uses ‖X‖∞≤1. The reported precision describes numerical propagation. The experiment would require repeated launches.

For the eight entries this number of rates is minimal among fixed binary settings. The two positive blocks have an eight-dimensional interior since the uniform mode can take the remaining probability. Seven linear rates leave a line through any interior input. The test constructs such twins for each schedule. The times were selected for conditioning and positive weights. No shortest duration is claimed.

## A common weight and a lost comparison

The row for m₀+m₋ in the inverse is strictly positive for both pairs. Choose the stop with probabilities proportional to those weights. The click rate times 10.571197 on 02 or 7.592952 on 45 gives the same total. This is a weight on the two detectable modes, unrelated to a rest mass. The separate prior probabilities remain undetermined if the uniform part can move between fields.

On eleven test inputs, four unused stops per pair agree with predictions within 10⁻¹². An independent sum over paths checks all eligible comparisons through 90 writes. Eight further inputs test predictions for pair 24. Swap the opposite Y polarizations ±.6 between equally likely fields. Even the full sum K₀+K₋ stays fixed, yet the largest rate changes are .024889 and .019143 on 02 and 45. The [action test](../row_19/cut_correlation.md) uses this distinction. The [history test](history_cone.md) shows why the order of the summed matrices can miss a reversal.

## 2b · Does the comparison pick a geometry?

For known f, pair 24 alone at writes 3,5,7,9 has rank four in both panels with inverse factor below 134. Its first opportunity at write 1 gives no signal. At 3, D/p² for D=p²−|k⃗|² is above .999999 in each panel. At 5 the directional contribution is clearer and the determinants are .002697790 and .004058027.

In the [affine construction](affine_patch.md) the randomized weight m gives the same curvature scale in both panels. The five-write answer with one common normalization gives **two** scales. Both are operational detectors. An independent clock or interval measurement must decide which, if either, supplies a physical gain. The [scalar comparison](../row_26/two_tails.md) shows exactly what the second scale could buy. No point of this preparation space has yet been identified with the location of an observer.

Run `python -m model.candidate_laws.reciprocal_seam_v4.openwave.row_28.pair_chart` from the repository root.
