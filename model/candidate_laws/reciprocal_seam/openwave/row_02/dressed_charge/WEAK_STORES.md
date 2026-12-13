# Can a single ordinary opening expose a payment to its holder?

**A selector can compare each outcome with the other holder's entire idle sample.** On the two prepared rings each of the sixteen outcome pairs gives full contrast. A local store that changes place each time gives zero. Two correlated stores pass all four comparisons of like outcomes while hiding a conditional shift of half their range. Comparing unlike outcomes exposes it. A common store escapes all sixteen comparisons. [Two field clocks](WEAK_PAYMENT.md) detect such a transfer on an instrumented example.

[Calculation](weak_stores.py) · [Counts and controls](weak_stores.json) · [Independent checks](test_weak_stores.py) · [Scalar inequalities](WeakStores.lean) · [Balance at the opening](../enclosure/transport/transfer/birth/README.md)

## Two locations, one service

Use the [separated rings](../ring_reference/copies/README.md) at footprint 79044661257994, release `20261203-electric-seams-v1`, run `level202-r7904`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. The archive gives the contacts and the original stay on A–H. Everything below is calculated on replicas. Add 1553752000 to A = 664, H = 688, B = 996 and K = 999. The bridge joins A to B.

1. Prepare the same colours, uppers, stationary electric gradient and c5 background as on the two rings. Replace B's double by a lower. The charges agree. A controls a balanced selector. On its second path exchange A and B before service. The exchange writes zero. With free propagation parked, expose both pairs A–H and B–K once. One responds to a double and vacancy. The lower and vacancy on the other pair give a quiet record. There is no inverse opening.
2. On the second path exchange AH, AB, BK, AB, AH, AB in this order. The first five swaps interchange H and K. The last exchanges the senders. Swap the two private collar registers including the blank. Use no other copy of the active location. These controls, the coherent selector and access to the private coins are supplied extensions of the [c1 apparatus](../../../SPEC.md#declared-construction). An uncontrolled location record would spoil the test.
3. Label a terminal outcome by two bits, move and coin. On the second path only, choose which bits to toggle. For the first bit exchange A and H once and supply a minus sign on this path. For the second complement the collar coin. All four settings are fixed before reading an outcome. At A measure X or Y of the selector. A and H compare the order, signed contact and coin. Keep both exits, the other pair and all four outcomes.

On the first path the move writes +3 on AH, and stay writes zero. The six routing writes on the second path are $(3,0,-3,-3,0,3)$ for move and $(3,-3,0,3,-3,0)$ for stay, in the listed edge orientations. Adding the initial BK write leaves just the first path's result. The order toggle reverses the write along with the order, and its minus sign compensates the opposite column signs. Thus the same terminal labels, flags and field translations meet for every pair of terms. This holds on arbitrary common incident fluctuations in the parked comparison. Unmodelled dynamical phases or apparatus records require calibration. The routing pulses occur after the service whose payment is under test.

## What the sixteen readings bound

Let $f_i$ and $g_j$ be the complete normalized records left on the two paths for terms $i,j$, including any purifications. Use the same coordinates for a tested holder in both descriptions. The mask for this pair is their bitwise difference. Assume that the analyser leaves this holder alone and aligns the measured words without selecting on its records. With unnormalized path sizes $a,b$ the conditional selector reading is
$$
 X+iY = \frac{2ab}{a^2+b^2}\langle f_i,g_j\rangle .
$$
A lower bound $z_{ij}$ on the positive X contrast bounds the magnitude of the overlap from below. A missing comparison gives bound zero. The native amplitudes have equal size. The inequality also covers unequal yields.

For a fixed left outcome $i$, let $p_j$ be the complete frequencies on the right path alone. The reference for the left holder is its reduced record on that path **with no remote selection**. For this to be an idle comparison, preparing and opening on the right must leave that unselected record as on a calibrated quiet trial. A local trace-preserving remote operation has this property even with initially entangled stores. A shared switch can violate it.

Set $L_i^2=\sum_j p_j z_{ij}^2$. Purify the opposite mixture as $\sum_j\sqrt{p_j}g_j\otimes|j\rangle$. Its projection onto $f_i$ in the first factor has norm at least $L_i$. Take the normalized projection as the purification of the live record. The distance between these pure records is at most $\sqrt{1-L_i^2}$ in trace distance, and restriction to the holder can only reduce it. Thus the shift of a holder moment of width $W$ is at most $W\sqrt{1-L_i^2}$. Interchange rows and columns for the other holder.

For finite standard deviations $\sigma_f,\sigma_g$ one can instead use
$$
 |\Delta S| L_i \le (\sigma_f+\sigma_g)\sqrt{1-L_i^2}.
$$
Subtract the two matrix elements of the same moment centred on the two means between these purifications. Each centred vector is orthogonal to its own input. The other vector's orthogonal component has norm at most $\sqrt{1-L_i^2}$. This also explains why high visibility alone gives no finite price bound on an uncalibrated store.

## Counts and attempts to fool the comparison

Each mask and basis uses $2^{22}$ independent simulated copies. All X exits are positive. Given $n$ copies in a term with zero dark exits, use $z=\max(0,2\exp(-t/n)-1)$, $t=\log(32/.01)$. Otherwise subtract $\sqrt{t/(2n)}$ from the positive fraction before converting to contrast and clipping below at zero. The binomial zero-failure probability and Hoeffding bound each spend $.01/32$ per pair. This gives simultaneous 99% coverage over all sixteen X readings. The smallest lower bound exceeds .99998457. Even without knowing the weights, the shift is below .00556 times either the width or the sum of standard deviations for positive calibrated scales. For a design width of 1/6 the limit is .000926 in the corresponding moment units.

| Change on otherwise matched copies | Observers' contrast |
|---|---|
| Omit the route or retain the location in the collars | Zero everywhere |
| A distinct local bit flips on the active side | Zero everywhere |
| Only move with coin one flips that bit | Zero on its row and column |
| Shared Bell pair, active bit copied into the move decision, coin unbiased | One for equal moves, zero across orders |
| Change every nonzero strict current amplitude by a factor $i$ at either orientation | Equal moves agree, opposite moves give opposite unit Y readings |
| The same store changes on either path | One everywhere |

The Bell control changes the service. In either location the two local projectors select the bit, with each divided by $\sqrt2$ for the two coins. The unselected idle bit is uniform. Conditional on move the live bit is one. A perfect diagonal comparison misses the change. The phase control preserves the alphabet, contact routes and rotational symmetry.

This test bounds a local payment relative to quiet service. The quiet drift, interactions with the holder, advance of the total energy moment and field placement require separate measurements for an absolute price. The [reciprocal echo](../enclosure/transport/transfer/twins/README.md) addresses a different pair of coherent inputs.

~~~sh
p=model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge
python -B -W error -m "$p.weak_stores"
python -B -m pytest -q -p no:cacheprovider -W error -o consider_namespace_packages=true --pyargs "$p.test_weak_stores"
~~~
