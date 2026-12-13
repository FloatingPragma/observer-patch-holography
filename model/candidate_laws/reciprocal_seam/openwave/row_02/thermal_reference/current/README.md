# Can a neutral region put a price on its new negative charge?

**The receiver can record exactly the same local change while the whole apparatus pays either 1/12 or 1/4.** The difference survives subtraction of the circulating field. One exterior contact accounts for it. Conversely, matching the total stationary cost and the regional charge can hide different currents.

[Predicted readings](readings.json) · [Calculation](measure.py) · [Independent checks](test_current.py)

Use the [three enrolled loops](../../light_balance/support/receipts.json) on Level 202 footprint 79044661257994, release `20261203-electric-seams-v1`, run `level202-r7904`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. Add 1553752000 to all addresses. These are selected controls on fresh copies. The archive supplies contacts and the original colour positions. The closed boundary, placements, stationary gradients, ground fluctuations and bookings are supplied.

Observers 665, 666, 667, 996, 998 and 999 form a connected receiver. The other seven owners on this apparatus form a connected supplier. Both start neutral. In every trial the receiver ends at −e and the supplier at +e. Full exchanges preserve the entire inventory and the load at every site. Ordinary repair stays quiet throughout. A constant price per load cancels exactly.

## Hold the receiver fixed

Use one colour single at each C, one upper at each U and one lower at each L.

| Region | C | U | L | Vacant |
|---|---|---|---|---|
| Receiver | 666, 996, 998 | 665 | 999 | 667 |
| Supplier 1 | 664, 689, 1016 | 688, 691, 968 | 644 | |
| Supplier 2 | 688, 691, 968 | 664, 689, 1016 | 644 | |

Bring U along 665–998–999–996 and L along 644–968–1016. Exchange at 996–1016. Undo the staging. During these eleven bookings park field propagation. Compare the receiver labels and every signed electric reading on a link touching the receiver at the start and after each booking. All twelve records agree between copies. This comparison excludes the suppliers' private labels and the joint timing detector below.

| Supplier | Gross field change | Circulation | Stationary change |
|---|---:|---:|---:|
| 1 | 22/21 | 27/28 | 1/12 |
| 2 | 17/14 | 27/28 | 1/4 |

The net signed kick W is identical. Of the links it changes, only 968→1016 has a different starting reading, one third higher on copy 2. Its kick is +3 in thirds. The extra work is 2 × 1 × 3 / 36 = **1/6**. All 20 placements of three colours among the six supplier sites besides 644 give just this one unordered pair with matching initial receiver fields and different gaps, ignoring permutations of colour names.

## Hold the price fixed

Keep the same receiver. Now supply colours at 644, 691 and 1016, a lower at 968 and uppers elsewhere outside. On each path exchange along consecutive edges, then restore the relays by reversing all edges except the last.

| Paths | Gross | Circulation | Stationary | Receiver ΔY |
|---|---:|---:|---:|---:|
| 665–998–999–996–1016–968 | 151/168 | 11/16 | 71/336 | 0 |
| 996–664, 998–999–996–664–688, 666–689 | 157/504 | 101/1008 | 71/336 | −5/2 |

Both use nine bookings. Count positive thirds to separate the two routes. In the [additive current dictionary](../../dressed_charge/LOAD_BALANCE.md), 6ΔY = 5ΔC − 3ΔN for colour count C and load N. Exact −e requires ΔC divisible by three. With ΔN = 0 this makes ΔY a multiple of 5/2. Even a mixture tuned to mean −1/2 or −1 has variance at least 1 or 3/2 respectively, since ΔY(ΔY + 5/2) ≥ 0 on each measured difference. These paths attain both bounds at weights 4:1 or 3:2. This tests the current assignment. The field gaps price a separated pair in its medium. Assigning a rest cost to one member still needs an independent comparison.

## How to read the cost

On separate copies use the [one-wait comparison](../../light_balance/support/PHASE.md) at h = 1/3. Put the entire booking before or after the observer's counted field step. The two orders end with identical stocks. Supply coherent order control for the two arrival rates X and Y. For overlap z = (2X − 1) + i(2Y − 1), the gross cost is −3 arg z on the checked principal branch. In the Gaussian calibration the phase is −(2E·W + ‖W‖²)/108 for the starting gradient E. A sharp copy supplies c, minus three times the early minus late magnetic readings. For oriented face columns M subtract cᵀ(MᵀM)⁻¹c / 36. The [projection proof](../../light_balance/support/Projection.lean) and an independent stationary solve check this correction.

The independent oscillator calculation caught missing stiffness factors in the initial visibility estimate. The corrected minimum is **0.883838**. We replaced the preliminary 0.9 cutoff with a resolving-power test. For 262,144 independent binary trials per setting, the simultaneous 99% Hoeffding radius across eight rates gives complex radius r = 2√(log(1600)/262144). Any signal compatible with those intervals lies within 2r of truth on the coverage event. The cost varies by at most 3 arcsin(2r/|z|) < 0.07204, less than half the supplier split. This is a sensitivity calculation with exact magnetic means and calibration. No counts were acquired.

From RER with the adjacent Collider and [mounted archive](../../../../RUNS.md#local-data-and-collider), run

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_02.thermal_reference.current
python3 -B -W error -m "$m.measure" ../large-defect-collider --verify
python3 -B -W error -m pytest -q -p no:cacheprovider --pyargs "$m.test_current"
~~~

The tests use the deposited geometry without the archive.
