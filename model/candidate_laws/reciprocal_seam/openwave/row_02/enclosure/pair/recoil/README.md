# Can the released field move the lower away from 7120?

**Every final reading in which 1553777120 loses its lower differs from the separated release by at least 17/216 in absolute additive work.** This holds at every initial occupation of the loop mode under the hypotheses below. Three powered exchanges reach the least expensive stationary alternative.

[Exact readings](readings.json) · [Calculation](measure.py) · [Independent checks](test_recoil.py) · [Separated pair](../README.md)

Use the last release in the ten-owner experiment, Level 202, release `20261203-electric-seams-v1`, run `level202-r7904`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. Omit 155377 from addresses. The aperture, bookings and release are simulated on the archived contacts. The owner reads −3 in thirds at release. Test for a change to 0 or +1 after free exposure.

## What could pay?

Keep the two lowers, six colours and two uppers, one stock per site. Assume the absolute additive generator on this closed apparatus is stationary field work W plus the [positive mode price](../../../../row_26/catalogue_source/stress/NOTE.md) times occupation plus a constant for this inventory. This requires unchanged material and support contributions across placements, no other work store and conservation on energy sectors, stronger than mean balance. It allows any common price per load. No such complete material balance is established by the field readings.

Solve the stationary fields from nine independent outward sums and zero loop circulation. Of 1,260 placements, 1,008 lose the lower at 7120. Four minimize W on that subset at 53/216. The release has W = 1/6. With unchanged mode occupation, the least difference is **17/216**.

The full stationary range is 1/6 through 161/72, of width 149/72. The only loop has stiffness six. At h = 1/3 its angle θ satisfies cos θ = 2/3. One quantum costs 3θ > 3 sin θ = √5. Changing occupation by any nonzero integer leaves an absolute mismatch of at least √5 − 149/72 > 17/216. The initial circulation can have many occupation outcomes. None bridges the gap. This is an absolute energy test, with no reduction modulo a clock phase.

## Positive control

Hold propagation and exchange 6928–6931, 7120–6928 and 7120–7123 in order. The signed increments at the first owners are −1, +3 and +1. At 7120 the outward sum is now +1. The other lower remains at 7041. The [first magnetic reading](../README.md#the-observation) is −4/3. Subtracting its square divided by 24 from the released quadratic reading 23/72 gives 53/216. This powered control verifies the changed charge and stationary endpoint. It makes no claim of minimum controller work.

The bound concerns disappearance of a local reading. It cannot distinguish exchange of identical lowers with unchanged occupancy or determine either rest energy. An additional material mode, a changing interaction or an external supply would require its own measured balance.

Run from RER with the adjacent Collider and [mounted archive](../../../../../RUNS.md#local-data-and-collider).

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_02.enclosure.pair.recoil
python3 -B -W error -m "$m.measure" ../large-defect-collider --verify
python3 -B -W error -m pytest -q -p no:cacheprovider --pyargs "$m.test_recoil"
~~~
