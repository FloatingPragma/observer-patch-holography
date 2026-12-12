# Which part of the stationary field can five exchanges price?

**Five local bills recover 5/36 on the three hexagons around the negative single.** This prices the field of a neutral group with three balancing colours. The original partner stays neutral on the two stationary preparations. Substituting a double at the source preserves all five prices. Enlarging the apparatus by one hexagon can separate the five readings from the stationary difference.

**[The measured correction](PHASE.md)** recovers the stationary difference on each of the five apertures from the arrival rates and the first magnetic response. [Two observers](DISCHARGE.md#which-observers-can-exclude-the-same-explanation-on-all-five-apertures) rule out returning all of it as light from the opening field alone while their charges match the blank.

[One split, two receivers](branches/README.md) · [Radiation on a single contact](ringdown/README.md) · [Reversing a repair](fringe/README.md) · [Placements with no radiation](medium/README.md)

[Receipts](receipts.json) · [Apertures and calculation](measure.py) · [Collider meter](meter.mjs) · [Independent checks](test_support.py) · [Light comparison](../README.md)

## What is removed?

Use footprint 79044661257994, release `20261203-electric-seams-v1`, run `level202-r7904`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. Add 1553752000 to each short address below. A is 664, its partner H is 688 and B is 667. The archive gives contacts, loads and charges. The static fields, blanks and bookings are calculated on fresh copies. Each receipt in `source.contacts` gives both addresses, slots and ports.

Keep the 13 measured charges. On the blank, empty A and three of the six +1 sites. Leave H upper and every other stock in place. Supply the gradient with these signed outward sums in thirds, zero magnetic mean and common vacuum fluctuations on each copy. The [field calibration](../../../../SPEC.md#declared-construction) gives work W(E) = ‖E‖²/36 in the same units as the light comparison, half the numerical prices in the [three-contact study](../../../row_23/charge_origin/README.md). The Collider checks both static means through one update.

Write D for outward sums. Exactly one of the 20 choices gives zero interaction with the blank. Remove colours 666, 691 and 996. The difference d is Dᵀz with z equal to −1 at A, +1 at 666, 689 and 691 and zero elsewhere. Thus ‖d‖² = 5 and d·E = z·DE = 5. The blank E−d is orthogonal to d. The other 19 absolute interaction terms are at least 1/126. The total work is 355/1008 and the blank costs 215/1008.

## Read one exchange per copy

Park the field step. Stage the indicated full exchanges before pricing the last one. Each leaves the seam to be priced untouched until the final exchange, which adds +1 there. Reverse all bookings and verify the opening. The apparatus can move H during staging. No staging work enters the last-swap price.

| Last exchange | Earlier exchanges | Opening | Field work |
|---|---|---:|---:|
| A→B | A–H, B–666 | −6/7 | −5/252 |
| A→H | A–B, H–691 | −11/7 | −5/84 |
| A→996 | A–B | −4/7 | −1/252 |
| B→666 | none | −33/28 | −19/504 |
| H→691 | none | −23/28 | −1/56 |

Along each row d reads −1. The sum of changes (2E + 1)/36 therefore equals W(E−d) − W(E). No sequence here removes the group. A separate ordinary comparison of A with vacant B distinguishes the double by a split. A common energy per load cancels from every exchange and changes the price of removing the four stocks. **The single's total rest price stays open.**

## Change the boundary

Four of nine neighbouring hexagons have every seam enrolled. Add each separately, holding new sites vacant to keep the source fixed. The receipts retain their actual archived charges. Two extensions to 17 owners and 20 links preserve the unique zero. Across 996–999 a second zero appears at colours 644, 666 and 1016.

Across H–691 the aperture grows to 16 owners and 19 links. The old five-link change has unit circulation around the new face. No partition has zero interaction. The selected group's stationary field costs 47/351, its interaction costs 1/108 and removing it releases **67/468**. The five bills instead give **97/702**. Comparing the sums on the original and enlarged apertures resolves their 1/1404 difference if each bill has absolute error below 1/14040. These exact calculations make no sampling claim.

From RER with the mounted archive and adjacent Collider, run

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_02.light_balance.support
python3 -B -m "$m.measure" ../large-defect-collider --verify
python3 -B -m pytest -p no:cacheprovider -q --pyargs "$m.test_support"
~~~

The tests use the deposited receipts alone. They solve the cuts and loop equations independently and check each exchange with the Python material rules.
