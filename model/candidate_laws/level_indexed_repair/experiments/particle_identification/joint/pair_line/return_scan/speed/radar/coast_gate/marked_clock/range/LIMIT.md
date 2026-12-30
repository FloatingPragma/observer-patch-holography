# A common work ruler on each fixed absorbing chart

**The direct and X-returned preparations have exactly the same limiting work length on each collar.** On width 8 the nine traversed contacts from V to W sum to 7.329065 work-range units; the V–W chord is 0.812042. Width 9 gives slightly different lengths. The high-dose result also has a finite counterpart: two suitably chosen purchases started at the live marked-clock cut give exactly the common incremental work calibration. The doses that produce this equality have not been identified.

| Collar | V–W along nine contacts | V–W chord | V–S along eight contacts | V–S chord |
| --- | ---: | ---: | ---: | ---: |
| 8 | 7.329065 | 0.812042 | 6.514845 | 0.995567 |
| 9 | 7.329836 | 0.812228 | 6.515445 | 0.996075 |

The [grounded-ruler calibration](../../../../../../../../propagation/ordinary_front/single_issue/unprepared/concurrent_clock/segment/range/README.md#a-held-prediction-for-changed-hands) derives the Green matrix from complete three-door turns. The [gravity team's dose-limit experiment](../../../../../../../../../source_cone_geometry/free_release/ow26_closure/retained_source/shell_balance/wake/reporter/prepaid/exterior/stationary/circuit/held/radar/release_range/dose_limit/README.md) bounds the errors from vacancies and unfinished turns. The additional apparatus here is the finite motor drive on the two copies made just after W's acknowledgment. [Live acquisition](acquire.py) · [Marked-clock records](../README.md)

### Why the limit survives the live motors

On a fixed finite chart, count the working slots from u to v in A. The working adjacency here is symmetric and every station can reach a grounded collector. Thus L = 3I − A is positive definite and its Green matrix G = L⁻¹ is nonnegative. Equivalently, P = A/3 is the substochastic transition matrix and G = (I − P)⁻¹/3. The two preparations and both circulations have exactly the same A at a given collar width.

For buyer j let u be the vector of final issue counts with N extra grants **minus the counts on the independently cleared live blank**. Both copies of that arm start with the same holdings and ready doors before the purchase. The payment sequence at each station follows its three doors cyclically. The difference between two prefixes of this sequence pays each slot uᵢ/3 times up to a signed remainder of magnitude at most 2/3. At most three working slots enter any station, so their total incoming discrepancy r has magnitude at most two per station. Let Δs be the difference of settled holdings (each zero or one), and Δw the difference of cumulative withdrawals at the working stations. Subtracting the two stock balances gives

$$L(u/3)=N e_j+r-\Delta s-\Delta w.$$

Both exposures retire one payment at each of the three taps during eight H turns and six S turns. Each reserve funds its specified turns in full. Retiring an incoming motor ticket cancels its own addition at that tap before the next service. The only optional extra withdrawal is one unit at W. Thus ‖Δw‖∞ ≤ 1, even if buying changes whether the additional S payment occurs. For the normalized work column H = u/(3N),

$$\|H-G e_j\|_\infty\le 4\|G\|_\infty/N.$$

More generally any uniformly bounded change in the motor withdrawals contributes only its bound to this numerator. Bounded starting-stock differences add their bound if unlike openings are subtracted directly. Comparing each purchase with its own blank removes that term. No equality of the starting hands between the two source preparations is needed. The proof concerns completed service with sufficient journal capacity. A motor that removes work in proportion to N or a boundary that changes with dose requires a new bound.

### How large a finite purchase suffices?

The squared work range is Dᵢⱼ = Hᵢᵢ + Hⱼⱼ − Hᵢⱼ − Hⱼᵢ using one purchase at either endpoint. Its limit is (eᵢ − eⱼ)ᵀG(eᵢ − eⱼ), positive for distinct sites. Indeed L has largest eigenvalue at most six from its three slots, so this limit is at least 1/3. The nine traversed edges and two reported chords on the actual charts all exceed **13/20 in squared range**. The [chart check](limit_read.py) verifies reachability to ground and compares the full adjacency in both arms and circulations. It uses the existing maximum-principle approach: a sparse solver proposes one barrier and ten Green columns. Integer residuals certify ‖G‖∞ < 69 and a maximum column error below 1.4 × 10⁻¹⁰. The displayed lengths are rounded to six decimals.

The absolute error of any of these squared ranges is at most 16 × 69/N. Consequently, at **every dose N ≥ 20,000**, the direct/reflected length ratio is bounded above by √(1763/1487) < 1.089 for each chord and each traversed edge. The same bound holds for the ratio of the two edge sums. This is a sufficient dose, not a measured transition. In particular, if H's period is equal across the two exposures, multiplying by the [75/56 time bound](../README.md) gives less than 1.459. Comparing this product with a free projectile speed ratio still requires a calibrated physical ruler and control of the guide and detection delays. [Kinematic premises](RangeCalibration.lean)

### When finite purchases give exactly G

For a buyer on a fresh copy of a fixed live cut, compare two positive doses N₁ < N₂. Require matching **final** holdings and ready doors at every working station and equal cumulative withdrawals there. The initial doors are already common to these copies. Then the difference in issues is an integer number of complete turns at each station. The incoming discrepancy, final holding difference and withdrawal difference all vanish. Dividing the issue difference by 3(N₂ − N₁) gives **exactly G eⱼ**. The two live surveys can have different intermediate books and motor timings.

Such a dose pair exists on this finite law. For each N list the settled holdings, ready doors and bounded integer withdrawal vectors, jointly for all enrolled buyers and source preparations. This list takes only finitely many values. The [checked finite-increment lemma](RangeCalibration.lean) gives matching positive doses among the first |Σ| + 1 trials when Σ contains all such joint signatures. To certify a *particular* pair, compare holdings by the price of each next payable task on disposable copies, compare the ready doors by their paid slot or by the issue counts modulo three from their common opening, and verify the retired totals per recipient. Equality of the nine link prices at 192 grants between arms need not establish any of these closure conditions, or equality of that finite reading to its limit.

An alternative finite protocol lets the live motors finish on separate copies, then buys one grant at the same station repeatedly, clearing after each. The stable holding and door patterns eventually repeat. Over a complete period the per-grant column is precisely G eⱼ; two arms can use a common multiple of their periods once warmed. The measured [321-release work cycle](../../../../../../../../photon/static_response/six_ranges/work_ruler/README.md) is an instance on a different chart. This warmed purchase and the live two-dose comparison both calibrate a response of the chosen absorbing chart. Neither gives a physical length calibration on an unprepared Level 202 sphere.

Run `python3 -IB limit_read.py` in the native scientific environment to reproduce the two graph checks, integer bounds and length enclosures. The program solves no large-dose repair run.
