# Which end pays when the lower arrives?

**A moment balance across the opening can separate the lower's price from its neutral partner's. A reversible support can hide the whole payment.** In a three-turn test, leaving the same support in place gives a stay probability of one with or without the payment. Switching to a fresh independent support for the last turn gives ½ in the payment control.

[Readings](readings.json) · [Calculation](measure.py) · [Independent checks](test_birth.py) · [After the opening](../../../../ring_reference/copies/centroid/README.md)

## A field change of known size

Use the [separated rings](../../../../ring_reference/copies/README.md) on Level 202, footprint 79044661257994, release 20261203-electric-seams-v1, run level202-r7904, manifest SHA-256 c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac. The archive supplies the enrolled contacts and the original **stay** on the selected pair. Both alternatives below are calculations on prepared copies. Keep the second ring quiet and its bridge at zero. Starting at A = 1553752664 and H = 1553752688, the first ring holds a double, a vacancy, three colours and an upper. The stationary outward readings along the ring are (−3,−3,−1,1,3,3)/2 in electric thirds. The magnetic mean is zero with the common c5 fluctuations.

On one ordinary opening H receives a negative lower with probability ½ (move), a neutral upper otherwise (stay). In each outcome A gets the other single. Both collar coins count. The only possible electric write changes −3/2 to +3/2 on A–H. **Every immediate square is unchanged**, so the mean field moment change F vanishes for any fixed placement of the local conserved quadratic terms, including the mixed and magnetic terms. The displacement preserves the covariance. This observation concerns the opening before free propagation. The [subsequent traces](../../../../ring_reference/copies/centroid/README.md) challenge an isolated local assignment over longer intervals.

There is a clock qualification. On move the circulating quadratic price is 1/24, exactly offset by the stationary drop. On the [principal additive clock](../../../../../row_26/catalogue_source/transfer/NOTE.md) only the circulating term gains the factor θ/sin θ, with cos θ = 2/3. The excess is **0.005350501362**. Assigning just this extra term to the midpoint would give F = 0.002675250681. That location is supplied. A different stress partition, strain dependence, stored binding energy or support needs its own reading. The [clamped pressure cancellation](../../../../../row_26/catalogue_source/transfer/NOTE.md) concerns stationary mixtures on a different aperture.

## A comparison independent of the upper's price

In a common inertial projection give A position 0 and H position 1, dividing all energy moments by the measured baseline. Let J sum position times energy. The [boost balance](../../../../../row_26/catalogue_source/stress/total/retained/ledger/pump/force/boost/NOTE.md) for complete symmetric conserved stress advances J by the integrated momentum times c² divided by the baseline. For an isolated system at rest this advance is zero regardless of the duration. A service rank supplies no duration.

Let S be the change of the remaining moment including holders, drives, flags and any omitted field or interaction terms. Assign stock energies locally above vacancy. A double at A initially and an upper at A finally have coefficient zero. On move the receiver therefore gives

    lower price = calibrated advance − F − S.

The stay version has the upper price in place of the lower price. For zero advance and the local quadratic assignment a positive 1/12 on the lower requires S = −1/12 on move, whatever the upper costs. Averaging instead gives (lower + upper)/2 and loses this separation. The total energy balance and the identification of the stationary body still need independent checks.

**When is selection legitimate?** Conservation in the mean alone does not imply a balance on the selected output. Let U be the full isometry, Q the fixed double–vacancy input sector and P the move projector. The [strict column](../../../../coherent_reference/split/README.md) gives Q U† P U Q = Q/2 for arbitrary incoming fields. The two coin terms each have squared amplitude ¼ and translate the field unitarily. A support extension must preserve this identity. Suppose Jout U = U G, with G the incoming moment plus the calibrated advance, and P commutes with Jout. If G preserves Q, twice the expectation of U† P Jout U equals the incoming expectation of G. This proves the conditional comparison even with fluctuating incoming fields. Both sector preservation and the boost law through this service are open.

More generally take a unit input v in Q. If the norm of (1−Q)Gv is at most l and the norm of (Jout U − U G)v is at most r, the error is at most **l + √2 r**. Indeed T = U† P U satisfies T² ≤ T and QTQ = Q/2, hence ‖(1−Q)Tv‖ ≤ ½. Apply Cauchy–Schwarz to the two residual terms, using ‖PUv‖ = 1/√2. Add errors in F, S and the advance to that budget. Without a sector bound even zero mean initial momentum need not survive selection.

## Can the holders detect a payment?

On separate replicas retain the coins, with no intermediate location report. Finish the primary pass before the booked inverse. Use the [c1 echo](../../../../coherent_reference/split/README.md) with the field parked. Write b for the original input, s and m for the normalized stay and move words including the column signs and electric shifts. The echo interchanges b and p = (s+m)/√2 and fixes q = (s−m)/√2.

1. Open b. Apply the [−i phase setting](../../../../light_balance/support/fringe/README.md) on m.
2. Undo the opening. At H apply three positive [antipodal pulse pairs](../../../../coherent_reference/split/README.md). This multiplies both weak labels by −i and leaves vacancy unchanged. With ideal controls the input to the last turn is (b+q)/√2 up to phase.
3. Echo again. Count stay, move and restored blank. In the ideal calculation the final word is s. Opening a restored double during preparation would invalidate the sequence.

As an added control, assign each single an arbitrary extra price u and the double 2u. Let a two-place store hold another u at H (0) or A (1). Interchange (b,0) with (p,1) and fix their orthogonal complement. This preserves both the total added energy and its first moment exactly. The test uses the full five-entry echo with both coins. Before the last turn the shared store gives the superposition of (b,0) and (q,1). Both finish with the store at A and interfere perfectly for every u. A new store at H leaves distinct final records. The probabilities become (½,½,0), even when the earlier store is retained. This is a control for an unpriced material contribution. It does not establish conservation of the full field generator or a physical implementation of the store.

For a **fresh, independent** last turn, suppose the balanced input is calibrated, the only additional action leaves normalized support records f and g on p and q, and the support moment has spectral width W. The stay probability is (1 + Re⟨f,g⟩)/2. The moment difference is at most W√(1−|⟨f,g⟩|²) by the two pure records' trace distance. A stay rate of at least .99 with W = 1/6 bounds this difference by √11/100, below 1/12. These are design values. To bound S itself one must also calibrate the change on q, bound any branch dependence within p and cover all work and momentum transfers. Neither a wide unknown store nor a shared store meets the fresh narrow reference premise. No absolute price or 511 keV calibration follows from the echo alone.

Run from RER. Omit the Collider option for the stored inputs.

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_02.enclosure.transport.transfer.birth
python3 -B -W error -m "$m.measure" --collider ../large-defect-collider --verify
python3 -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_birth"
~~~
