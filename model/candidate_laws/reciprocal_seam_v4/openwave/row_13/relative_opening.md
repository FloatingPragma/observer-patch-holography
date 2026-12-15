# A separation price without a dipole reading

**Use the same meter twice, once in each direction.** Seven free visits after the [single opening](single_extension.md), the paired price of the separated arm still exceeds the compact arm by at least 25 rungs on N. On P it is at least 334 rungs lower. A low enough P reading certifies a vacancy gap without identifying where the gap lies.

[Bounds and control words](relative_opening.json) · [Integer calculation](relative_opening.py) · [Independent extrema and controls](test_relative_opening.py)

## 2a · A common pair of endpoints

Keep both arms of the same Level 202 follow-up, release `20261203-electric-seams-v1`, radius 7,904, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. Start either mobile low pair before A, including coherent sums. At G14 move both arms left by 196, and open one arm by 288 as before. Count continuing records including waits. Stop fresh trials there or at G21. Only 45–46 acts at G and both places are vacant. All nine stocks lie inside 47…455 between **1557806861 and 1557806862**.

Record the active price R in rungs of 1/108 radian per record, then reverse just this panel, slot x to 502−x, and record Rᵣ. Keep the parked companion, exterior, active matching and clock setting fixed. Include every reciprocal write. Compare (R+Rᵣ)/2 on the two arms. Mean readings on separate copies suffice for the contrast. A **single-trial** inference requires the two readings on the same word.

For a supplied joint detector, add R to an empty degenerate pointer, pay the reversal, add Rᵣ to the pointer, then undo the reversal and its payment. One sharp bank starting at rung 16,380 of 0…32,760 suffices since each of 455 cuts costs at most 36. Each word and the bank return. The summed answer can dephase different totals. Both price questions pulled back to the input are diagonal on this support. No orientation or dipole record need remain. Holding G, the remote permutation, pointer and reset are supplied. The returned bank makes this a price measurement. It yields no net extraction on the return cycle.

## 1 · What survives the subtraction

Take Q=0 on N or 3 on P, and s the mobile charge on the left of each cut, in thirds. A forward internal cut costs (s−Q)². Its reversed mate costs s². The 47 prefix links remain at Q². Hence

    (R+Rᵣ)/2 = 251 Q² + I,           I = Σ s(s−Q) = −Σᵢ<ⱼ qᵢ qⱼ |xᵢ−xⱼ|.

Extra empty space at either end changes only a common offset when both arms and calibrations use the same panel. A uniform entering field k would likewise replace the internal constant by [k²+(k+Q)²]/2 per link. This identity assumes the same quadratic meter and a common background. A varying field along the guide need not cancel.

At G14 a common translation changes the two P readings by equal and opposite amounts, nine rungs per slot. Therefore equal weighting is necessary among normalized linear combinations that reject arbitrary translations of either arm. Even allowing a rule affine in the two **mean** prices under independent lotteries only adds an offset and an overall gain. Single-trial nonlinear observables are outside that claim. The four measured means give opened minus compact without fitting a coefficient or resolving a dipole. Moving the reversal endpoint left by h slots on compact P alone raises this contrast by 9h/2. At h=128 it erases the entire 576-rung saving at G14, and at 129 the sign reverses. All stocks still fit. This is a control on the shared endpoints.

## 2a · Seven more unmonitored visits

Use the [reachable intervals](single_extension.md#2a--release-both-arms-again) with every charge ordering allowed inside each separated interval. Starting at its left, append an empty place, positive or lower from the remaining counts. Add the cut price unless at the final place. Take the extremum over choices and include the fixed links between intervals. The check also enumerates the orders with spare places at the most expensive cut. Bounds hold on every terminal report, including coherent launches.

| G21 reading | Compact P at least | Open P at most |
|---|---:|---:|
| Forward | 2,225 | 2,060 |
| Reversed | 2,189 | 1,977 |
| I, optimizing both orientations jointly | −24 | −358 |

On N the two readings coincide at every word. The previous 263 ceiling and 288 floor still apply. The P contrast stays negative even with unequal nonnegative weights shared across arms. Only equal weights remove the translation term exactly. Absolute errors below 12 rungs per mean including calibration preserve both signs. This contrast measures the internal contribution to the price under this subtraction. The actual switch debit uses the forward price.

**An independent gap test.** For P calibrate on contiguous CUC CLC CUC, where C is positive, U upper and L lower. Its I is −12. A trial at least 346 rungs below this paired reference certifies **at least 29 vacancies in one fractional gap**. Indeed s(s−3) is negative only at 1 and 2, where it equals −2. There are at most six such gaps. Before and after the single lower, positives can each traverse these values once per run and the two uppers can add at most two repetitions. Thus the eight mandatory links cost at least −12 and 173 extra negative links are needed. If only the mean is measured the bound is on the **mean** largest fractional gap, at least 173/6. For measured contrasts subtract the combined uncertainty from 346 before dividing by twelve.

The individual bound is sharp. On the same ordered word start at 161. Add 29 vacancies after ranks 1,2,3,6,7 and 28 after 8. Alternatively add 87 after 1 and 86 after 8 only. Both controls give exactly **1,907 forward and 1,895 reversed**, with the same charge order and possible even signs. One separates both triple boundaries and the other leaves both touching. These are supplied detector controls, outside the G21 support claim. Meter readings alone therefore cannot identify breakup of those specific groups. The opening remains a paid intervention. No spontaneous threshold, absolute mass or new OW-04 persistence claim follows.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_13
.venv/bin/python -B -W error -m "$m.relative_opening"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_relative_opening"
~~~
