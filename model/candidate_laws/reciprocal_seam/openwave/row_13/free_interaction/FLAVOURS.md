# Which pair costs can two charge preparations distinguish?

**Three partitions and 109 independent phase comparisons resolve every two-holder effect visible to this rectangular test.** The lower–upper control missed by [the first 27 comparisons](BASIS.md) now shifts the one-record phase from **−0.057894 to −0.061227 radians**. The original three partitions work for lifted angles. Replacing just the last partition also fixes an ambiguity in predicting other angles modulo a full turn.

[Exact design](flavours.py) · [Layouts, settings and controls](flavours.json) · [Independent tests](test_flavours.py)

## Read the same nine twice

Use the complete Level 1 chart of release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. The enrolment is archived. These are simulated follow-ups with the same supplied controls and [clock convention](BASIS.md#the-reading-and-its-precision). Keep the companion at 9 throughout. On the [prepared source](../uniform_source/README.md), the neutral nine contain two lower weak stocks L and one upper U. The positive nine contain two U and one L. The companion is respectively U and L. Each preparation's herald has probability 1/108 given the admitted contacts and colour tips. Local outward sums in thirds distinguish L, U and colour C as −3, 0 and +1 on these occupied sites. No colour name enters the comparison.

A setting in the receipt is [layout, i, j, k, l]. Compare a weak stock at i against j within its triple by the [compensated exchange](../contrast_floor/README.md). Compare that phase change with a second weak stock at k versus l within a different triple. Hold the third weak site fixed. The pointer uses fresh copies at both angles and both waits. Resolve each terminal word, with no intermediate readout. A setting is a contrast of conditional probabilities assembled across trials.

* For the 27 symmetric settings take LL with spectator U on neutral. Repeat with UU and spectator L on positive.
* For the 55 ordered settings put L in the first changing triple and U in the second. Use spectator L for neutral or U for positive. Both give the same mixed price if the pair costs are fixed. Repeat across all three spectator positions to check that premise.

In layout 1 use (6,10,37), (20,11,39), (7,36,78). Compare L at 6 versus 10 and U at 7 versus 36. The native prediction has mixed phase −4 M/54 per record with M the inverse-Laplacian rectangle. Insert an extra work price 1/50 when 6 has L and 7 has U. Exactly one corner pays. Under the same phase conversion the new phase change is −1/300 radian. Changing only lower sites, as in the earlier test, leaves that extra cost additive or zero. This control is a detector check on a changed clock price. It is absent from the native prediction.

## Why the rank is 109

Allow arbitrary fixed pair costs for the three labels at each pair of holders. Remove the two one-site terms and constant by subtracting the row and column for C and adding the CC entry. Each residual table has four entries. Denote them by symmetric arrays LL, UU and one ordered array LU. UL at i,j means LU at j,i. There are 36 + 36 + 72 = 144 scalar values.

For a specified ordered choice X,Y the stationary mixed price is

    K_XY(i,k) − K_XY(i,l) − K_XY(j,k) + K_XY(j,l).

All terms involving just one changing label cancel, even if a fixed spectator or the companion contributes to them. The stationary phase advance at n records is the price times −n/6. No extra charge-product multiplier belongs on the entries of K. For the native quadratic these entries already equal H_ab (q_X−1)(q_Y−1)/9. The three native multipliers of H_ab/9 are 16, 1 and 4.

The symmetric rectangles kill every f_i + f_j, a space of dimension nine. The ordered ones kill every a_i + b_j for i ≠ j, of dimension 17 since all a equal and all b their common negative is the only redundancy. This leaves ranks at most 27, 27 and 55. The exact calculation selects independent rows and verifies a nonzero square minor of each of those sizes, attaining the bounds. These null terms describe this detector. Other comparisons involving changes of inventory or one-site phases could impose further constraints.

On a single partition there are just four independent contrasts per pair of triples since each side gives two independent position differences. This gives 12 per symmetric block and 24 for the ordered block. Two partitions cannot attain even the symmetric bound. The three below attain all three. Fewer than 109 scalar contrasts cannot resolve a real vector space of dimension 109 by these linear observations.

## Predicting phases through a full turn

Write A for the chosen rows of one block. On independent columns J every other rectangle w has coordinates w[J] A[:,J]⁻¹. The script checks reconstruction exactly on all 378 symmetric and 756 ordered rectangles. With layouts 0,1,2 the symmetric minor has absolute determinant one. The ordered minor has absolute determinant three. All measurements within those three layouts use integer combinations of the chosen rows. Yet advancing the second ordered pivot by one turn, holding the others fixed, changes the prediction for (6,7,10,20) by −2/3 turn. The original angles alone cannot see this distinction.

Use layouts 0 and 1 unchanged and replace layout 2 by **(11,10,78), (20,37,7), (6,36,39)**, called layout 3. Both minors now have absolute determinant one. Integer products of the 109 measured stationary phasors therefore predict every stationary rectangular phasor without choosing any winding. This does not determine arbitrary real prices beyond their period. Maximum absolute sums of reconstruction weights are 30 symmetric and 48 ordered for this alternative.

## Controls and limits

The [delivery calculation](../uniform_release/measure.py) checks 3,888 signed arrivals per collar per layout and class. All eight maximum residual radii stay below 0.00175. Some delivered triples are disconnected. The [phase bound](BASIS.md#the-reading-and-its-precision) applies separately on each class. Relative visibility exceeds 0.9999993 and moving modes contribute below 0.000001702 radian to each mixed advance at any wait. Independent propagation checks the one-record comparison for all choices of changing flavours and spectators. At 0.0001 radian total error per pointer phase, including the mode effect, direct mixed error is at most 0.0004. This resolves the 1/300 control. At the successive waits 1, 16, 256, 4,096 and 65,536, with the first lift fixed, price error is at most 6 × 0.0004 / 65,536 per selected contrast. The alternative then predicts any mixed price within 0.00000176. These are required resolutions.

General three-holder effects can escape or imitate pair costs. For example a price for three simultaneous lower stocks never acts here. The independent test inserts one unit when 6 and 20 have lower stocks and 7 has an upper. In the control rectangle on layout 1, moving the spectator lower between 20, 11 and 39 gives mixed prices 1, 0 and 0. That disagreement rejects a single fixed pair model. The same check with arbitrary integer pair tables gives the same contrast at all three spectator positions. No inference of binding or free motion follows from the rank.

From the research root use

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_13.free_interaction
.venv/bin/python -B -m "$m.flavours" --archive
.venv/bin/python -B -m pytest -q --pyargs "$m.test_flavours"
~~~

Omit `--archive` to use only the packaged enrolment.
