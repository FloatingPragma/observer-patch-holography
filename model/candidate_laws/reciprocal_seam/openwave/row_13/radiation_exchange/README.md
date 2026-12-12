# Who can pay 1/18?

**[Can the nine keep their joint signal elsewhere?](../intact_release/README.md)** Both releases score above 7.999999 out of eight. Under exact work conservation with the same inventory, every different set of nine holders scores at most five, even when all nine stay connected. The group may be pinned to its launch sites. On a separate preparation five local charge readings identify all six opportunities for balanced transfer. Two pairs of assignments still look identical until the holders compare occupancy. Ordinary release leaves the charges in place.

**A second group can pay on six of the 810 neutral assignments. Radiation cannot pay on this chart under exact conservation, even with unlimited quanta.** The paired move is available to a controller. Ordinary release leaves both groups in place.

[Exploratory design](DESIGN.md) · [Exact proof](PROOF.md) · [Spectrum](spectrum.json) · [Routes and pointers](match.json) · [Acquisition](match.py) · [Checks](test_exchange.py) · [External supply](SUPPLY.md)

## What the observers compare

Use release 20261203-electric-seams-v1, Level 1 seed 2026120113, manifest SHA-256 af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3. The archive supplies observer 0's 80-owner component. These follow-ups use the [uniform deliveries](../uniform_source/README.md) and [path preparations](../../row_14/separated_clock/README.md). At each site compare occupancy and the sum of signed seam readings in thirds, checked against the peers. Resolve words on separate copies. No individual route is inferred inside a coherent comparison.

Pair all [minimum charge changes](../first_change/README.md) on disjoint holders eligible on **the same word**. Require zero total work including both redistributions and any radiation, with no changing auxiliary or interaction energy. The [proof](PROOF.md) fixes every radiation occupation and the total steady price, removing the radiation allowances in specified disconnected-pattern exclusions. It also tightens the [two-level bound](SUPPLY.md).

A tree centred on (u,v) uses signed exchanges to shift the flux by the gradient of a potential φ equal to +1 at u and −1 at v. In units of 1/18 its price is 2(qᵤ−qᵥ) + ‖Dᵀφ‖². A gradient has no circulation, hence no magnetic cross term. Its pairing with electric readings gives qᵀφ even with transverse radiation. The two disjoint shifts are orthogonal. Observers can price the pair from local sums and check the whole configuration separately.

| Preparation | Disjoint pairs tested | Jointly eligible cases | Joint price |
| --- | ---: | ---: | --- |
| 13 neutral | 3 | 6 pattern and pair combinations | +2/18 |
| 13 positive | 1 | 0 | Both require work |
| 14 neutral | 2 | 6 distinct assignments | 0 |
| 14 positive | 2 | 0 | Opposite prices on different words |

## A concrete exchange

On neutral word 48 of the [path test](../../row_14/separated_clock/compare.py) the 11–8 region takes 1/18 and 38–39 returns it. Holders 4,8,9,10,11 change their sums from (0,0,1,1,−3) to (1,−3,0,0,1). Holders 36,37,38,39,77 change from (0,0,−3,1,1) to (1,1,0,−3,0). For 11–8 with 38–39 the compatible indices are 48,129,405,414. With 38–77 they are 730 and 739. The receipt gives the transpositions, labels and shifts. This is **1.851514%** of the full-duty probability and **1.850594%** at half duty. Eligibility alone says nothing about the spontaneous move rate.

For each case separately, swap the local charge word and its translated image as a reversible block, with the inverse on the image and identity elsewhere. The whole operation conserves work. The component bookings need not do so separately. The match supplies neither a trigger nor a causal carrier for the price between the two groups. All 36 single-or-vacancy columns of [primary repair](../../../electric.py) keep labels and flux. Induction and zero divergence of the free step fix the occupancies and sums during ordinary release. A double beside a vacancy is a live control with changes 0 and ±3. A neutral rearrangement can also change occupancy while keeping every charge sum.

## A direct clock comparison

Use the [controlled early and late routes](../../row_14/transfer_clock/README.md) on fresh sharp words. A supplied binary pointer selects transferring before or after n free comparisons. At the end the two alternatives have the same signed translation and stocks. The parties keep equal counts on continuing local records under c3 and c6. The registered c4 phase requires the same action calibration and zero additional linear seam term as in the [stationary clock](../../row_14/separated_clock/README.md). No intervention occurs during the wait.

Because the added translation is a gradient, the face factors agree. The electric square changes by the signed price in eighteenths on each comparison. Writing that integer as d, the relative phase is −nd/108. Compare the plus readings of two pointer quadratures, with probabilities (1+cos(−nd/108))/2 and (1+sin(−nd/108))/2. At 150 the second gives **0.008250** on the paying region and **0.991750** on the supplying region. Disclosure of which route was taken gives half on each setting. The joint route and idle both give (1, 1/2) at every count. Only the separate stock and signed transfer readings distinguish these two. These are predicted probabilities. They require a coherent path controller and a calibrated clock. They do not establish an unbooked exchange.

## Replay

Run from the research root in the model environment. Omit the archive flags for the bundled chart. The [earlier stationary lists](../free_threshold/README.md), [small supports](../first_change/README.md) and [closed product search](../../row_14/common_rest/README.md) are separate inputs. The independent tests check the decisive witnesses.

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_13.radiation_exchange
d=model/candidate_laws/reciprocal_seam/openwave/row_13/radiation_exchange
python -B -m "$m.spectrum" --archive
python -B -m "$m.check"
python -B -m "$m.match" --archive
python -B -m "$m.supply" --archive
python -B -m pytest -q "$d"
(cd Lean && lake env lean -j1 -DwarningAsError=true "../$d/Exchange.lean")
~~~
