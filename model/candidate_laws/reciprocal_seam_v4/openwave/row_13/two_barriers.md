# Can one charge travel far on a limited electric excursion?

**The rate of distant arrivals has an upper bound from earlier electric measurements, even if the endpoint price is unrestricted.** Start three touching charges on the registered path. At write 1400, if the rightmost charge has reached place 435 or farther with probability at least .411, a separate earlier detector must fire at a rate above 10⁻⁸. Its signal requires an electric change of at least 77 rungs on the CLC launch. No earlier detector is inserted in the terminal trial. A two-sided extension below covers any single escaping rank on longer guides.

[Certificate](two_barriers.json) · [Calculation](two_barriers.py) · [Checks](test_two_barriers.py)

## 2a · Two readings

Use the [three live charges and N or P parking](work_order.md#2a--three-live-stocks-from-each-inventory), Level 202, radius 7,904, release 20261203-electric-seams-v1, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. Holders 1557806667, 1557806666, 1557806669 release two positives C and one lower L at 220…222, any order and colour correlations. Keep incoming −3 in thirds, all 445 contacts on 4…449, electric waits and fixed exterior. Count aligned continuing records from just after G. These are simulated follow-ups with preparation, alignment and horizon supplied.

* At any fixed write n≥1 compare the three occupied places. Let f count the fraction with at least one occupied place on 435…449, starting at holder 1557804679. The earliest possible front from 222 reaches 435 at write 778.
* On fresh copies select uniformly a visit 1…n. Immediately **before** it, locate the middle occupied place. Score a mark if it lies on a link served next with left endpoint ≥291 **and** the squared electric cuts on the 445 links sum outside 5521…5681. Call this rate p over all attempts.

Then

    f ≤ .002 + n (.000092 + 2√p).

For CLC the initial electric sum is 5605. Place units are links and one electric rung costs 1/108 radians per continuing write. Sharp electric readings alone suffice. The inequality does not bound peak switch work, whose meter includes exchange. Use an upper confidence endpoint for p and a lower one for f when testing the inequality. A bound of 10⁻⁸ requires exceptionally many copies. Neither the earlier rate nor the terminal escape frequency is assumed known.

**Reverse control.** Start CLC at 346,347,446 (1557804393, 1557804395, 1557806147). The last spacing is 99. Both CLC launches have identical sharp electric and full G price, with 45–46 vacant. The same upper bound now applies to the chance that **all three** return to places ≤395 and, if L is leftmost, it is at ≤328. Here p is measured on this control. This checks the effect of the initial separation even when the endpoint price alone has no resolving power. At launch the two position readings distinguish the arms with certainty.

## 1 · Why the second endpoint matters

Subtract 221 from all positions and write x<y<z. The electric excess e above 5601 is the dot product with

    LCC  (−27, 11, 9)       CLC  (5, −21, 9)       CCL  (5, 3, −15).

Use a product of two positive scores TₓT_z with identity on y. T_z keeps low centres up to R=194. Tₓ keeps low centres up to S=127 **only if the first rank is L**, otherwise Tₓ=I. Both are nearly one at the touching launch. Compare each actual visit with independent rank turns at these slopes on unrestricted coordinates, retaining the label sectors. The turns agree except on a served meeting. Group inputs by the served link (k,k+1) of y or its waiting place. Both maps preserve each block, which the scores also respect.

Replace left meetings and right meetings in that order. Every intermediate map is isometric: in a fixed y block the corresponding outer coordinate occupies the same link on meeting inputs and stays off it on other inputs. At a left meeting the independent spectator z has the same charge and turn on either output. Thus T_z alone has identical pullbacks, even across the meeting boundary. Only (I−Tₓ)T_z matters. At a right meeting only Tₓ(I−T_z) matters by the same reasoning. These subtractions are crucial when a distant meeting could retain almost the launch price. The six-holder check tests both cancellations on every column of the native generator and detects interference with nonmeeting inputs. All comparisons use the entire unobserved wave, including interference with inputs without a meeting.

### Finite constants

Use the radius-145 single-rank columns of [the earlier middle-position proof](escort_bound.md), now for slopes −27,9,−15. T and P are sums of column outer products below or at the cutoff and above it respectively. Their sum differs from I by ≤10⁻¹³, their norms are ≤1+10⁻¹³, and each is transported by a free turn to operator error <10⁻¹⁹. The same bounds follow from the checked defects below 2·10⁻²² and phase chords above .014. Hence one can use P for I−T within this allowance. The diagonal entries at j are sums of the translated profile squares on the indicated centres, independent of visit. On any interval their sum bounds the squared norm of the corresponding square root restricted to that interval.

For 70≤k≤227 first compress the comparison to |e|≤80.

* Below k=140, only LCC or CLC at a left meeting can contribute to PₓT_z. Either implies z≥(16k−11−80)/9. Above or at 140 no cheap left meeting is possible, since z≤228 and CCL there also has e<−80.
* At k≥140 only LCC can have a cheap right meeting. It requires x≥(20k+9−80)/27. Thus a meeting near R puts the spectator beyond S. For smaller k the right meeting is far below R and can be bounded directly.

For the first case let M be the sum of Pₓ diagonals on k,k+1 times the sum of T_z diagonals on the allowed spectator positions, capping the latter by the norm bound. In the second case exchange x and z, using P_z and Tₓ. This bounds the residual score on normalized meeting inputs under **either** map, pulling the free spectator score back to the input. On the remaining inputs the two maps agree. Bound their residual by N, the largest over y=k,k+1 of the sum of input diagonal products over the remaining cheap LCC positions. This is a trace bound within each fixed y and colour block after pulling back the free turns. In the first case right meetings are still free. In the second case there are no cheap left meetings.

The score difference on the meeting block has norm ≤M by positivity. The two cross terms cost at most 2√(MN) since the product of meeting and remaining input norms is ≤1/2. The [integer calculation](two_barriers.py) rounds squares upwards at 10⁻³⁶ and bounds M+2√(MN) below .00008204 on the left and .00006649 on the right, allowing the near-identity errors above.

For k<70 the left meeting needs no price restriction. The Pₓ square-root norm on that link is below 3.21·10⁻⁹. For k<140 the right meeting has the same P_z bound. Each costs at most four times this amplitude by expanding the two pullbacks around their difference supported on the meeting link. At the right wall replacing an outward hop by the actual wait costs at most 4·.00000217 by the same argument with T_z on 228,229. At the left wall subtract T_z as before, then Pₓ vanishes there. Adjacent links never fire together. These wall comparisons may be made after restoring all physical meetings. The **total per visit** is below .000092 on the unmarked inputs.

Restoring a marked probability pᵢ costs ≤2√pᵢ by trace distance to the normalized unmarked input, with a factor 1+O(10⁻¹³) absorbed in the per-visit slack. Sum and use concavity. At the touching launch the low product is within 10⁻⁸ of one, at the control within 10⁻⁸ of zero. On the far terminal event its square root has norm below .00062, and on the return event the complementary square root has norm below .00045, allowing the same normalization. Splitting across the event and its complement costs at most twice this amplitude plus its square. These give the .002 allowance. No mark is interpreted as a joint trajectory.

## Both sides on longer guides

A separate asymptotic implication uses the [finite-wall bandwidth proof](work_order.md#what-extends) at fixed period seven, each link once, the same nonzero slopes and a touching launch at the origin. Use consistent exterior fields and subtract the coincident-position electric constant. Let p be the mean over the first n pre-visit cuts of the all-attempt probability |e|>D/10. For any fixed j>0 there is a constant Cⱼ such that for D≥Cⱼ log⁷(2+n),

    Pr(any |position| > D at n) ≤ 4n√p + (2+n)^(−j).

Indeed pull the **sharp** terminal cutoffs R=D, S=.65D backwards by the independent one-rank propagators on the finite guide. These are now exactly transported projections. Their errors on inputs farther than D/100 on the appropriate side of a cutoff are smaller than any required inverse power of n by increasing Cⱼ. The single-rank estimate applies to any interval of at most n visits and both walls. If the guide is too short to accommodate the bandwidth bound but reaches D, reduce the bandwidth to the one required by the proof, ≤D/100.

For a cheap left meeting involving L, either x is well below S or z exceeds R by more than D/100, by the slopes above. For a cheap right meeting near or beyond R only LCC is possible and x exceeds S by more than D/100. Thus each relevant residual product is small on the meeting outputs. For the opposite orientation reverse and negate the coordinates and negate e. The slopes in the same order of words are now (−15,3,5), (−9,21,−5), (−9,−11,27). Use S=.48D instead. The strict margins follow from 12·.47−5·1.01>.1 and 8·.99−15·.49>.1, absorbing the one-link offsets for large D. Sum both estimates as before.

This extends the earlier two-gap restriction to **one escaping rank conditional on electric excursions**. It allows every charge order, wall return and number of encounters. No claim is made that the excursions are rare on the actual release. The proof supplies neither a free dissociation threshold nor a mass or identification of the full nine-stock inventories.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_13
.venv/bin/python -B -m "$m.two_barriers"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_two_barriers"
~~~
