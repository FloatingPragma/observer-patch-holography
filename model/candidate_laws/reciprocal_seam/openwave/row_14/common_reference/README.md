# What remains when the outside charge is subtracted?

**A measurable interaction inside the nine costs more in the neutral preparation on both camera layouts.** Moving the outside charge and adding freely circulating radiation leave this comparison unchanged. On six matched comparisons the *whole* neutral field costs less, even after removing all circulation. One common choice of the zero for charged groups can reverse the ordering attributed to the nine while preserving every whole reading. Thus the interaction is resolved and the independent rest comparison is open.

[Design](DESIGN.md) · [Charges and bounds](model.py) · [Camera](camera.py) · [Pulse experiment](finite.py) · [Record](record.json) · [Tests](test_reference.py)

## Compare the same nine

Use both [camera releases](../camera_release/README.md) and the three [transfer clock](../transfer_clock/README.md) positions. These are commissioned copies using the enrolments of two Level 202 encounters shared between layouts. The archived encounters alone lack the prepared signal. On matched copies the central owner 1553016904 reads positive inner and negative outer shells on N. The exchange score after one field record exceeds seven for N and P. The separate charge comparisons used here can destroy that contrast. No postselection follows the herald of 1/3456 per class on the prepared inputs.

Each owner reads the signed outward sum q in units of e. On each of A, B and C two positions read 1/3 and a uniformly placed weak port reads zero or −1. On N one triple has a zero weak reading. On P one has a negative weak reading. The probabilities for that exceptional triple are (1,4,1)/6. The outside port at p reads zero or −1, balancing the nine. Keep the products of the actual readings on each copy before averaging over the 81 assignments. No colour labels are needed. Write Q = 0 or 1 for the total inside.

### What can be measured independently?

For every pair i,j send one raw third along an enrolled path by exchanging its endpoints. The signed electric response, summed back along that path with the same orientation, has a gradient part Rᵢⱼ. It is independent of path. In a graph with oriented incidence D let G invert DDᵀ on balanced inputs with one owner grounded. For a path vector v, Dv = eᵢ − eⱼ, and

    Rᵢⱼ = vᵀDᵀGDv = Gᵢᵢ + Gⱼⱼ − 2Gᵢⱼ .

This effective resistance also follows from the full local enrolments. It measures a second difference in work. Adding one raw third twice on identical paths and differencing the three *gradient* prices gives Rᵢⱼ/9. Only a single transfer on a separate copy is needed for the signed field test. The [small-sphere experiment below](#the-finite-clock-test) resolves this response directly. On Level 202 we bound it from observed enrolments without assuming the small sphere's frequency gap.

The [conserved square](../../row_13/unconditional_breakup/PROOF.md#static-endpoint-comparison) in raw electric units contains the orthogonal gradient 3DᵀGq, where q now includes the outside charge. The remaining transverse electric and magnetic part is nonnegative and conserved on free records. At fixed charges, projecting onto the gradient removes that part at any wait. The work above the specified common vacuum therefore gives

    W = Wgrad + Wres
    Wgrad = ½ qᵀGq = −½ Σ(i<j) qᵢ qⱼ Rᵢⱼ .

The second identity uses total charge zero. It requires no individual potential reference. Wres includes any additional divergence-free component. Compare means in the same field work units as the transfer clock. Split the sum by the endpoints that the observers actually use.

    I = −½ Σ(i<j inside) mean(qᵢ qⱼ) Rᵢⱼ
    T =  ½ Σ(i inside) mean_P(qᵢ) Rᵢₚ
    mean(Wgrad) = I + Q T
    Δ = I_N − I_P = mean_N(Wgrad) − mean_P(Wgrad) + T .

This defines a signed pair statistic on the nine. The means in T are 1/6 on each outer position and zero in B. T is calibrated from each individual return distance and the charge means. An outside-only price would fail the [two-layout clock test](../transfer_clock/README.md#a-prediction-from-the-cuts-alone). The independence of Δ holds for fixed enrolments and joint charge records. Changing the preparation can change it. The earlier exchange score is certified over its own clock interval.

## Level 202 results

At the opening the field is supported on the occupied tree with zero magnetic displacement. Replace every R by path length on that tree. The same calculation gives the **full opening** work, including its subsequent freely moving part. It predicts Δ = 10/9 on I and 32/27 on II. Subtracting these from the respective tree T reproduces all six independent one-record P minus N phase readings in work units, (19/18, 8/9, 19/18) and (53/54, 53/54, 53/54). This checks the observer signs and scale. The full enrolled graph gives different prices.

| Layout | Δ on the full graph | Product of means control | Upper bound on whole gradient N minus P, original / opposite / near |
|---|---|---|---|
| I | [0.58103512, 0.76633257] | [0.33335171, 0.42965584] | −0.02605069 / −0.06847496 / −0.07298234 |
| II | [0.61201159, 0.71844531] | [0.33492007, 0.39869400] | −0.04660304 / −0.07548809 / −0.07599210 |

These are outward bounds over completions of one survey. The control discards charge correlations. Its disjoint intervals show how to detect this error.

**Local sign proof.** Among the coefficients of R in Δ the positive terms sum to 11/18. The only negative coefficients are −1/27 on the three pairs in B. For a unit flow between two distinct sites the voltage test +1, −1 there and zero elsewhere has gradient squared norm at most 3 + 3 + 2 = 8. Cauchy's inequality gives resistance at least 4/8. On the connected middle triple use a unit flow along each internal path to bound the three resistances from above by distances summing to at most four. Thus Δ ≥ 11/36 − 4/27 = **17/108** on every completion with at most three enrolments per owner.

**Sharper certificate.** The [survey](../../row_13/contrast_floor/camera/README.md) supplies a connected component of 890 owners, 1,148 links and 95 exposed slots whose unobserved peers lie outside the survey. For an upper price use only measured links. For a lower price short the entire exterior to one owner and grant every exposed slot a link there, keeping parallel links. Both inequalities hold for *any* balanced injection by minimizing squared current. The upper flow extends by zero. Shorting the paths outside can only reduce their cost. [Rational elimination](network.py) recovers voltages for each terminal basis and checks all currents back on the original edges.

Let Gₚ on the inside have entries (Rᵢₚ + Rⱼₚ − Rᵢⱼ)/2. Let M be the difference of the two second-moment matrices restricted to the nine, N minus P. Then the whole gradient difference equals tr(M Gₚ)/2. Both bracketing matrices bound Gₚ as quadratic forms. To use those bounds with the indefinite M take a direction v, a = Mv and d = vᵀa. Remove aaᵀ/d and repeat to zero, skipping directions in the kernel. For each removed term bound aᵀGₚa/(2d) with the appropriate direction for its sign. Pilot integer directions sharpen the intervals. The exact zero remainder and inequalities are verified independently of how those directions were found.

## Why a rest comparison still needs a standard

The [minimum work for nested sets of observers](floor/README.md) gives a stronger ambiguity on each sharp record. A rule charging the nine alone and the same rule covering five surrounding rings with three allowed returns give opposite mean orderings on both layouts. Allowing eight return positions changes the sign again. These are lower bounds. The comparison below keeps a single convention for all six ensemble means.

Fix any one admissible completion. Let λ be the least of the six T values on this completion. Every Δ is smaller than **every** T by more than 0.0209. For the same layout this follows from the table. For the other layout extend M by zeros to the union of ten internal positions and add the diagonal of the difference of the two P mean vectors, here minus there. Since the diagonal of Gₚ is Rᵢₚ this tests Δ here minus T there. The largest certified upper bound in the cross comparison is −0.02091802.

Two ways of reporting the **ensemble means** are therefore possible.

| Account | Assigned to nine | Assigned to companion and interaction |
|---|---|---|
| Pair sum | I | Q T |
| Shift by one common charge reference | I + λ Q | Q (T − λ) |

All four columns of assigned costs for the respective preparations are nonnegative at the level of means. Individual sharp histories can give negative terms. Both accounts keep the measured T, Δ, every pulse response and every total phase and work reading identical. Only the allocation changes. λ is one number for the fixed graph across both layouts and all three probes. In the second account the assigned N minus P difference is Δ − λ, strictly negative. This ambiguity also follows from adding a linear charge term to each side of a balanced system, whose sum vanishes. No alteration of the law or detector is required.

A rule identifying the measured pair sum with rest energy would settle the sign by assumption. A further premise must tie a separately resolved rest response to this same group, for example a calibrated recoil comparison retaining the group and independently pricing its companion. The booked preparations, field work, charge table, quadratic phase convention and apparatus do not supply that premise. Neither physical nucleon identity nor a physical radial calibration follows here.

## The finite clock test

Use the separate [uniform Level 1 releases](../../row_13/uniform_release/README.md). They occupy the same ten sites in two orders, exchanging the roles of 7 and 9. Each of the 81 assignments now has the same weight. Both charge classes on both layouts were recorded. These preparations require a different source and have no claim to the Level 202 shell pattern.

On fresh calibration copies with the neutral inventory of the first layout, find one allowed assignment per endpoint pair with a zero weak port and a colour. The [bookings](finite.py) exchange them along a shortest path and restore all intermediate labels before the field appointment. The signed change from idle is one raw third along the path. The script checks every write and its inverse. Calibration can condition on the sharp record. These choices supply the response of the linear field on every copy, including different assignments or common incoming radiation. There is no work restriction on the terminal probes.

The [Collider reader](../../row_13/local_response/listen.mjs) evolves this *difference* by exact integer field arithmetic. Average the signed sum over the 231 counts from 0 to 230 of each observer's continuing field comparisons under [c2–c6](../../../SPEC.md#declared-construction), with weights for a sum of ten independent uniform counts from 0 through 23. The [spectrum and transfer proof](../../row_13/local_response/README.md#separating-a-lasting-response-from-a-pulse) bounds the oscillating multiplier by 2(6/24)¹⁰ in this average. The surviving constant subspace is precisely the gradients. For a path of length d the squared norm is d. Thus the absolute bias is below 2d/4¹⁰ + 2 × 10⁻¹² including both rounds of flooring. The 45 paths have d ≤ 5. For the control, send from 37 to 78 along two different routes. Their signed difference forms a six-edge circulation. At count zero the summed response is 6. The weighted sum is −0.000000000381 with exact persistent part zero. The [tests](test_reference.py) also evolve two copies with and without a common added circulation.

| Neutral probe / positive probe | Δ from finite readings | Whole gradient N minus P rounded |
|---|---|---:|
| 7 / 7 | [0.44863627, 0.44863956] | −0.168886 |
| 9 / 9 | [0.46837129, 0.46837483] | +0.008588 |

All four whole gradient readings recover the earlier independent gradient prices inside the propagated intervals. The deposited release work exceeds each gradient price by less than 0.00000012. These bounds concern simulated means on matched copies. Additional sampling, preparation or calibration errors would need separate bounds.

## Replay

Use release `20261203-electric-seams-v1`, Level 202 radius 7,904, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`, and Level 1 seed 2026120113, manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. The reader uses the deposited survey and receipts, the pinned sphere and the sibling Collider. From RER with NetworkX, NumPy, SciPy, SymPy and Node run

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_14.common_reference
python3 -B -m "$m.read"
python3 -B -m unittest "$m.test_reference"
~~~

All interval endpoints in the record use units of 10⁻⁸. The finite pulse readings use 10⁻¹². Calibration word numbers start at zero in lexicographic order of the three weak slots and exceptional triple.
