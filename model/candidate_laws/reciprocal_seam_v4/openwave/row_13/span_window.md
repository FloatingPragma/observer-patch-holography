# Can the nine settle inside a moving interval?

**No nine-member input on the opened twelve places can stay within ten consecutive places through six visits from A. By visit eleven, both outermost observers can report occupancy on the same trial.** Both horizons are sharp over the full permitted input family, with the initial stop at offset zero included. The sharpness controls need not belong to the narrower mobile pairs. The bounds also apply in every late window while release continues. The observers need only terminal occupancy reports.

[Stops and certified floors](span_window.json) · [Integer checks](span_window.py) · [Full release controls](test_span_window.py) · [Upper separation on the same guide](free_pair_gap.md)

## 2a · Two observers or four

Use the [twelve enrolled holders](open_tail.md) on Level 202 radius 7,904, release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. Keep three vacancies and the nine mobile members of N or P. Park the companion at 1557806159, the faces and the same exterior. The preparation is a simulated follow-up. It can be either unfiltered mobile pair, or any input in this inventory and electric boundary, including entangled colours. Number the sites from 0 to 11. Leave the [registered visits](../../SPEC.md#the-local-comparison) and electric writes live. A, B, C, D serve the following left endpoints respectively.

    A   8 4 0       B   9 3 7 1       C   6 10 2       D   5

Every holder counts continuing records including waits from release. Choose any multiple of four as the start of a window. On independent copies add one uniformly drawn offset from the table and stop there. No measurement, reset or selection takes place before the stop.

* **Exceeds ten places.** At least one of the pairs (0,10), (0,11), (1,11) reports both places occupied. Ask only 1557806156, 1557806145, 1557806850 and 1557806862. The ten-place interval may slide freely from trial to trial.
* **Spans all twelve places.** Ask only 1557806156 and 1557806862 for simultaneous occupancy at this matched count. All three vacancies are then between occupied places. They need not be consecutive.

| Shared terminal reading | Possible offsets | Probability greater than |
|---|---|---:|
| Exceeds ten | 1, 6 | .008900 |
| Exceeds ten | 1, 2, 3, 5, 6 | .016300 |
| Spans all twelve | 0, 1, 3, 5, 7, 9, 11 | .002290 |
| Spans all twelve, always just after A | 1, 5, 9, 13 | .000058 |

The third bound implies more than .001335 averaged over **all twelve stops** 0 through 11. The other five probabilities are nonnegative. Concatenating such blocks gives the same lower bound on the limiting inferior of the average, however late the experiment starts. The fourth bound holds at every post-A stop for any ensemble stationary under the complete sweep. For general inputs it holds only on the specified average. These are predictions across fresh trials. No path of one measured particle is inferred.

If all exchanges are paused and the electric waits retained, a packed preparation stays packed indefinitely. Absolute probability errors below .001145 per arm distinguish that control from the third bound. The weakest comparison in the table needs errors below .000029 against zero.

## 1 · A bound that allows interference

A vacancy pattern is a choice of three out of twelve addresses. For each of the 220 patterns retain its full colour and stock amplitude, including the transport writes. Use its squared norm as a variable. Resolving a visit into the specified disjoint gates is for calculation only. Each gate preserves the following constraints.

1. When both sites are occupied or both vacant the pattern probability stays fixed.
2. Otherwise two patterns differ by exchanging the occupied site and vacancy. Let m be their combined probability, preserved by the gate. Let u be either individual probability before and z either one after. Then **u+z ≥ 2m/7** for all four choices.

To prove the second constraint, the [local exchange](../../SPEC.md#the-local-comparison) gives transfer magnitude g sin(w)/w, with g=π/4 and w²=g²+[(E′²−E²)/216]². Every entering and outgoing cut in these inventories lies between −6 and 6 in thirds. Hence w² ≤ (11/14)²+1/36. Using g>157/200 and sin(w)/w ≥ 1−w²/6 gives transfer probability above 24/49. The decreasing sinc gives the upper bound 1/2. Thus both stay and transfer have magnitude below 5/7. The local alternatives within a fixed pattern map to distinct outputs under a stay or under a transfer, so this is also an operator norm bound between the pattern spaces.

Pull the two complementary pattern projections back to the same side of the gate. Write them as P and R. Their overlap norm is at most 5/7. The map x↦(Px,Rx) times its adjoint has diagonal blocks P,R with norm at most one and off-diagonal norm at most 5/7. Therefore (m−u)+(m−z) ≤ (1+5/7)m. This proves the inequality with arbitrary incoming relative phase. It also applies to mixtures. No successive pattern outcomes are treated as a classical walk.

### Certificate

Write p for the concatenated pattern probabilities. Each time slice sums to one. The equalities E p=b include the initial unit sum and the conservation equations. The inequalities G p≤0 write the second constraint as −5u+2(m−u)−7z≤0. The vector c picks the required patterns only at the selected stops. Thus c·p is the sum of the terminal probabilities. The calculation starts at the earliest chosen stop with unrestricted input.

A linear program proposes weights. Round to integers y,w with denominator M=2⁴⁰ and check w≤0. With e=M c−Eᵀy−Gᵀw, the lower bound is

    M c·p ≥ b·y + Σ over time slices t of min over patterns i of e[t,i].

Divide by M and by the number of stops. The replay checks each strict floor directly. Weight magnitudes below 2⁴⁶ and combined absolute column sums below 64 keep each matrix product and residual inside signed 64-bit range. The last sum and comparison use unbounded integers. No optimality or floating-point tolerance of the solver is needed.

## Sharp controls

* Through count five, pack positions 3 through 11 at release. The first move into 2 is at C on count three. No member reaches 1 until B at six. On that first possible passage the two transfers give probability above (24/49)², with 11 still occupied.
* Through count ten, prepare the inverse image of a word packed on 0 through 8 just after count five. Backwards it can reach 9 at five and 10 at two, too late for 11. Forwards the first possible sequence into 9, 10 and 11 is at counts nine, ten and eleven. The probability exceeds (24/49)³ with 0 still occupied.

On each first passage a miss would be too late and the other contacts are unitary. The tests propagate the complete signed inventories using the three even signs on the packed word. The inverse in the second control is supplied solely at preparation. Both controls show sharpness of the **horizons** from the A origin. The probability floors need not be optimal.

## What remains open

A uniform chance of extra vacancies inside the span excludes eventual **strict confinement** to the original width on this release. It is compatible with a high probability of compact readings and with a bound excitation with nonzero tails. The occupied end labels can be charged, and an internal vacancy need not divide the colours into two singlets. Only the [identified upper experiment](delayed_gap.md) resolves that specific separation. No irreversible escape, conserved breakup threshold, rest mass or physical distance follows. The [row 04 quartet](../row_04/SCOPE.md) has a different preparation.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_13
.venv/bin/python -B -m "$m.span_window"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_span_window"
~~~
