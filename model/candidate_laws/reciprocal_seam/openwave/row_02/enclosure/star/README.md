# When do three neighbours attain the electric minimum?

**The ordinary split alone misses 1/12. A recorded exchange at its neutral partner gives the required charge pattern.** The stationary field comparison then costs exactly 1/12 for a negative centre and three positive neighbours together. A nearby unsplit double passes the same electrical test.

[Sharp receipts and predicted fields](readings.json) · [Calculation](measure.py) · [Independent checks](test_star.py)

## What the neighbours recorded

Level 202, release `20261203-electric-seams-v1`, run `level202-r7904`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. The replay reads one authenticated directory block. These are selected examples near the [catalogue lead](../../catalogue_balance/README.md). The sharp idle arm has its own preparation. The primary flux entries measure **changes** from home, in electric thirds.

| Owner | Primary record | Charge after primary | Primary increments in slot order |
|---|---|---:|---|
| 1553777120 | double to lower | −3 | 0, 0, 0 |
| 1553776928 | vacancy to upper | 0 | 0, 0, 0 |
| 1553777123 | colour single | +1 | 0, 0, 0 |
| 1553777040 | colour single | +1 | 0, 0, 0 |

Centre 1553777120 meets those three neighbours in table order. In the [sharp booking](../../../../coupled/electric_run.cpp#L153) the upper exchanges at slot 1 with colour 1553776931 at slot 2. The two ends read +1 and −1, then both return to zero. Between the exchange and its inverse the three neighbours each carry +1. The upper is at 1553776931. Electricity leaves the colour names unresolved.

## Why the partner matters

Take a stationary electrical comparison calibrated to [outward charge sums](../../../../SPEC.md#electric-seams). For the field difference g against a blank, a change of −3 at a centre of degree at most three forces ‖g‖² ≥ 3. Equality requires −1 outward on each of three edges and zero elsewhere. Each neighbour must therefore gain +1. In all eight sharp strict terms a lower has an upper next to it. Subsequent ordinary services leave both alone. Against any sharp local blank the upper's charge difference b can be 0, −1 or +3. None gives +1.

For the edge reading x toward that partner, the two other centre links share −3−x. The partner's two other links share b+x. Thus ‖g‖² ≥ x² + (3+x)²/2 + (b+x)²/2 ≥ 27/8. Fewer links only tighten the bound. The isolated field cost ‖g‖²/36 is at least **3/32** while the upper remains there. A difference of two total field costs can include a background term.

## Price the stationary part

On fresh copies close the two enrolled hexagons through 1553776928 and the centre. Retain the link 1553777121–1553777132 to balance the eleven actual charges. Supply stationary gradients and common ground fluctuations. The blank empties the centre and its three neighbours after the exchange and leaves all other holders in place. On the same closed network the difference g is precisely the three-link gradient above. Its product with the blank field is minus the blank's outward sum at the centre, zero. This cancellation holds for any matched background with zero centre charge.

| Calculated comparison | Field cost |
|---|---:|
| Blank | 13/36 |
| Before booking, stationary | 659/1260 |
| After booking, stationary | 4/9 |
| Immediate excess above blank | 37/420 |
| Circulating part | 1/210 |
| Stationary excess above blank | 1/12 |

To distinguish the last two contributions start from the stationary field before the booking and keep the exchange. On a copy let the two faces report their first magnetic readings at h = 1/3. They give 0 and 1/3. The [projection](../../light_balance/support/PHASE.md) subtracts 1/210. The archive supplies neither this field preparation nor an absolute energy meter.

Owners 1553752816 and 1553752852 already have three positive neighbours after ordinary service. The first began and ended a lower, the second a double. Both have zero primary increments and the same minimum on matched blanks. A load reading or [repair against a vacancy](../../catalogue_balance/README.md#the-smallest-test-with-a-vacant-neighbour) separates them. The minimum prices a neutral group. The cost of supplying its members and a single rest energy remain open.

In the receipt each archive row lists the directory index, initial and final loads, initial and final thirds and three primary increments (−128 means absent). Link rows give the two addresses followed by blank, initial and final stationary readings outward from the first.

From RER with the adjacent Collider and [mounted archive](../../../../RUNS.md#local-data-and-collider), run

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_02.enclosure.star
python3 -B -W error -m "$m.measure" ../large-defect-collider --verify
python3 -B -W error -m pytest -q -p no:cacheprovider --pyargs "$m.test_star"
~~~
