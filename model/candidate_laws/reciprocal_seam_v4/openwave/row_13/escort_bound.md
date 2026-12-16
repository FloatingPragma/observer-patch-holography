# Can one charge escape while the other two stay behind?

**2a · A necessary earlier signal.** At any chosen stop n through one million writes, let x<y<z denote the occupied places. Take a separate fresh copy and choose uniformly one of the first n visits. Immediately before it, locate **only the middle rank y** in the ordered occupancy reports. Score one if its site is served on that visit and y≤196 or y≥246. Let p be the all-attempt success rate. Then

    Pr(max(y−x,z−y) ≥ 240 at n) ≤ Pr(x ≤ 100 or z ≥ 342 at n) ≤ n p + .002.

This includes an isolated single alongside any pair, with **no price, charge order, pair size or wall restriction** on the terminal event. For any integer d from 100 through 140, replace 240 by 2d, the outer cuts by 220−d and 222+d, and the middle cuts by 316−d and 126+d. When x>220−d and z<222+d the span is at most 2d, proving the first inequality.

[Certificate](escort_bound.json) · [Calculation](escort_bound.py) · [Direct checks](test_escort_bound.py)

Repeat the [three-stock release](work_order.md#2a--three-live-stocks-from-each-inventory) on mobile 4…449, Level 202 radius 7,904, release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. Holders 1557806667, 1557806666 and 1557806669 release two positives and a lower at 220…222. Include all orders, colours and coherent sums, with N or P parking and incoming −3 in thirds. Count aligned continuing records after G including waits. Keep all electric writes and the fixed exterior. The named holders compare occupancies on each chosen copy with no earlier tap. These are simulated follow-ups with preparation, alignment and horizon supplied.

For example, if the earlier rate is below .00005 through 1000 writes, the later opening rate is below .052. Use an upper confidence bound on p. Absolute errors cost n times the earlier rate error plus the terminal rate error. This is a conditional test. No upper bound on the actual middle rate is assumed or obtained. A middle signal can also come from translating a compact cluster. It is a frequency on fresh copies and gives no joint trajectory. The [two-gap test](return_twins.md) instead has an unconditional bound in its aperture.

## 1 · A conserved comparison outside a meeting

Follow the leftmost **place**. Until it shares a turn with the middle, its gate factors as the independent one-rank turn times the actual two-rank turn on the rest. The other pair may interact. Assign the pair the incoming field after this first charge. The cut sum fixes the one-rank slope b in rungs to 5 for C or −27 for L. For the opposite end use coordinates (442−z,442−y,442−x) with slopes −9 for C and 15 for L. In each label sector the independent product allows overlapping coordinates in the calculation. Actual occupied words embed isometrically with strict order. At any one turn the physical and product maps agree on every input except when the first two ranks occupy an active link together.

Use the [single-rank packets](triple_packet.md#1--why-all-three-separated-launches-last) on an auxiliary infinite line with the same seven slots and any proper continuation. Use radius 145 and one normalized column per centre. Omit the two exits of each column and reset its last phase as in that construction. These ideal columns keep their absolute profiles throughout the sweep. Write V for the current column matrix. The [disjoint exit estimate](return_twins.md#1--how-to-bound-an-entire-range-of-positions) bounds the operator error per visit or reset by ε=2·10⁻²². Overlapping columns have phase chords above .014. At every cut

    ‖V‖ ≤ h = √(1 + 580·2ε/.014) + 8ε,      ‖VV†−I‖ ≤ η = 10⁻¹³.

The first inequality uses the absolute column Gram row bound. For the second, every row has squared norm one by translation of the magnitudes. Thus h²I−VV† is positive with constant diagonal h²−1. Its off-diagonal entries have magnitude at most h²−1. There are at most 581 entries per row within the bandwidth.

Put r=245−d. Use the positive score S from columns centred at or left of r, and T from the remaining columns, each times its adjoint. They act on the first coordinate with the appropriate slope, preserving the other ranks. Their sum is within η of identity. On positions strictly beyond r+70 the norm of S restricted on the input is at most h·10⁻¹¹. On positions ≤r−70 the analogous bound holds for T. This follows from row and column sums of the omitted profile amplitudes. At 25 places use h·.0003 instead. The calculation checks these numbers for all four slopes with 280-digit intervals.

## Why the coefficient is one

Between two cuts an independent turn on the infinite line transports S at operator cost at most 4hε, including a reset. For the actual independent line there is also an end correction. The opposite end cannot be served by the first coordinate because two ranks are beyond it. Replacing the near wall by the infinite line changes an output only on the two wall sites, where S is within h·10⁻¹¹+η of identity on those inputs. For isometries U,W, subtract the identity contribution and expand the difference of the two pulled-back scores in U−W. The cost is at most 4(h·10⁻¹¹+η).

Now compare the physical and independent turns. Split the middle coordinate into the disjoint active links or waiting sites. Both turns preserve these blocks, and S acts within them. At a wait the difference vanishes. On a link k,k+1 with k>r+70 the maps differ only at an encounter, and then both output first coordinates still lie on that link. The same expansion with S near zero costs at most 4h·10⁻¹¹. On every remaining link the difference of two effects between 0 and h²I is bounded above by **h²I**, including interference with nonmeeting inputs. The middle position there is ≤r+71. The [six-site test](test_escort_bound.py) checks both block decompositions against the registered generators and detects nonzero interference across the meeting boundary.

Consequently each side's expected score can grow per step by at most h² times its earlier mark probability plus 9·10⁻¹¹. At release it is at most (h·10⁻¹¹)². For terminal P selecting positions ≤r−25, ‖(I−S)P‖ ≤ h·.0003+η. Expanding P−S around the two blocks of P and dropping the negative complementary diagonal gives P ≤ S + 2(h·.0003+η)I. Sum the two sides and telescope. Their earlier mark events are disjoint. The .002 allowance includes replacing h² by one.

**Control.** On P park three C and one L on the left with the companion L. Park the remaining inactive mobile stocks on the right. Release one C or one upper U at 220. With no partner there can be no meeting. The same one-rank argument for C bounds the chance of reaching ≤100 at write 840 below .001, with the far wall also harmless since S is near zero there. Direct replay gives under 10⁻⁹. For U the slope vanishes and the observed rate is .105625670 within 10⁻⁹. Errors below .05 per rate distinguish the two. This checks the charged single comparison. The theorem leaves the cumulative middle support, binding work and persistence of the full nine stocks open.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_13
.venv/bin/python -B -W error -m "$m.escort_bound"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_escort_bound"
~~~
