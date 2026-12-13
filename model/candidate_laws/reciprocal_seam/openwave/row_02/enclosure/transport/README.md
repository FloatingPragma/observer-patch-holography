# A complete turn of the negative single with the field returned

**One negative single can go once round a Level 202 loop, carry −e across every cut of that loop and return every field reading to its starting value.** The two returned routes give different interference phases. The signed field records predict both. A price attached to the intact group would shift those phases. A price carried by the lower throughout the trip cancels.

[Programs and rates](readings.json) · [Decoder](measure.py) · [Collider trace](meter.mjs) · [Independent oscillator](test_transport.py) · [Parity proof](Return.lean) · [Fewest exchanges and least peak work](short/README.md)

## Which comparison would weigh the lower?

Compare the [screened group](../pair/README.md) with the same stocks after the lower and its three positive neighbours separate and return. If a rest term applies only to the intact configuration, breaking up the group changes the phase during a wait. If it applies to the lower on its own, the two alternatives need a difference of exposure to that lower. The [residence test](../residence/README.md) checks when a difference of local clock counts can survive a reunion.

For the shortest check, swap the colour at 1553777123 with the neutral upper at 1553777121, wait one record and swap back. Compare with waiting in place. The lower at 1553777120 stays put. The extra link carries one electric third and belongs to no face on this aperture. The electric cost increases by 1/36, predicting phase −1/108 on the declared clock. In a second test the lower itself goes around the loop.

## Apparatus and readings

Use release 20261203-electric-seams-v1, run level202-r7904, manifest SHA-256 c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac. The archived [split](../star/README.md) supplies the lead. Take its enrolled hexagon through 1553777123, 1553777122, 1553777041, 1553777043 and 1553777040. Keep one outward branch per vertex, including two absent from the earlier ten-owner apparatus. The replay checks every link against the authenticated directory block.

Supply a single lower at the first owner, three equal pure colours at its neighbours and uppers elsewhere. Set the three outward means to −1, all others to zero, with the declared common field ground about these means. These are **simulated preparations and scheduled exchanges**. The archived lower does not travel this path unaided. The ring is the only active face of this instrument. Costs are mean field contributions above the common ground in /36 units. Each step marked as a wait uses the [declared clock and field step](../../../../SPEC.md#declared-construction). Exchange order by itself is not elapsed time.

At each exchange the two endpoints record the signed material transfer and agree on opposite changes of electric reading. Ignore free propagation when summing **material** transfers. Independently check the circuit of the lower label. A positive net write of three thirds at the sending end means that −e passed in the ring direction. A second detector compares a route with idle at equal elapsed counts, with all control records kept coherent. Use separate sharp copies for the signed path readings. Observing the path on the interference copy can erase its contrast.

## Same lower, different current

Move the pattern to the next centre with field propagation parked. Require the same three positive neighbours relative to that centre. Shortest paths use six exchanges. All twenty leave a unit of extra circulation. A lower peak cost of 7/36 suffices for a seven-exchange transfer with no circulation. Four shortest paths satisfy that budget and no transfer stays below it. Repeat the indicated choices six times, rotating the contacts with each move. The direct replay verifies the full paths.

| Control | Lower laps | Net material charge across each ring link | Field excess left above 1/12 | Change of phase with positive source |
| --- | ---: | ---: | ---: | ---: |
| Lower peak each time | 1 | 0 | 0 | 0 |
| Shortest each time | 1 | −2e | 6 | 2 |
| Alternate the two | 1 | −e | 3/2 | 1 |

The three mobile patterns end with the same local labels. If the remaining circulation is w, every ring edge has the same added reading w. Its price is 6w²/36. The [flux control](../../../row_31/loop_phase/README.md) prepares a separate circulation of three on the six links and takes one free step before the route. The incident magnetic reading is −6. Compare with zero and the opposite source on matched copies. The estimates use the in-phase and quadrature probabilities (1+V cos θ)/2 and (1−V sin θ)/2. The two nonzero signals have visibilities 0.2614 and 0.7150. Charge transport is not fixed by the itinerary of the lower alone.

## When is exact return possible?

Suppose the entire pattern is screened at each wait. Relative to the stationary gradient for that placement, a parked translation adds an integer k to the circulation x. The gradient difference is integral and has zero curl. The remaining divergence-free part on this graph is constant on the ring and zero on the branches. A free step maps (x,b) to (x/3+b/3,b−2x), where b is the face mean.

Start with zero residual. Write the readings with a common odd denominator. The numerator of b stays even, and that of x has the parity of the sum of the k values. On returning to the initial placement the gradients telescope and that sum is the signed write across each ring link. Thus an exact return with a write of three is impossible if every wait is screened. The [Lean proof](Return.lean) permits any number of matched waits.

Relax that one condition. A route of ten exchanges and four waits returns the field exactly, carrying −e. The minimum peak field cost for ten exchanges is 2/3. Another route with 36 exchanges and twelve waits attains the lowest possible peak 7/36, or 1/9 above the opening. [The complete finite search](short/README.md) allows arbitrary free waits between sequential exchanges. Both routes restore all stock labels. Individual uppers can change places. Equal-charge exchanges suffice to put even those tags back. Neither minimum includes controller costs.

## What remains in the phase

For each free interval n let Fₙ be the sum of the booked writes **after** that interval. Let Eₙ and E₀ be the signed electric means just before the interval on the moving and idle alternatives with no incident circulation. The [ordered displacement formula](../../../row_31/loop_phase/loop_phase.py) gives the phase

    θ = Σ Fₙ · (Eₙ + E₀) / 108.

Each earlier write contributes its propagated electric reading at n to every later write. The common input contributes twice. This regrouping uses h/(2κ) = 1/108. For the four waits the numerators are 6, 8/3, −12 and −21. The moving and reference fields coincide at the end. Changing the incident circulation leaves these closed comparisons unchanged. A separate 48-level oscillator calculation reproduces the complex overlaps within 10⁻⁸ for every source choice.

| Route | Predicted phase | Quadrature probability |
| --- | ---: | ---: |
| One neighbour away and back | −1/108 | 0.504630 |
| Ten exchanges | −73/324 | 0.611704 |
| Thirty-six exchanges | −29/108 | 0.632652 |

For a sensitivity check add a price of 1/12 only during intact arrangements. The three moving alternatives are unscreened at every wait, shifting the predicted phase by n/36 for n waits. The one-wait probability becomes 0.490741. Errors below 0.006 per probability separate the two ideal readings. Apply that same price to the lower instead. Each arm holds one lower on every wait, so the shift vanishes on all three tests. This is an explicit comparison of proposed extra terms in a simulator. It supplies no empirical evidence that an unmeasured rest term is zero.

A measured current and a phase on a closed path therefore coexist with the 1/12 field contribution. The peak is temporary work demanded by a route. A calibrated recoil or a comparison sensitive to the lower’s own energy above vacancy is needed to anchor OW-02.

## Replay

From RER, with the adjacent Collider and mounted archive, run

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_02.enclosure.transport
python3 -B -W error -m "$m.measure" ../large-defect-collider
python3 -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_transport" "$m.short.test_short"
~~~

From Lean run `lake env lean -j1 -DwarningAsError=true ../model/candidate_laws/reciprocal_seam/openwave/row_02/enclosure/transport/Return.lean`.
