# Which parts of a measured current predict both sponsor counts?

**2a and 2b · Level-indexed repair v0.1, bounded Level 202, opening 1486.** Use the same pair of cuts that define the [path currents](../../../experiments/tidal_shape/reply_area/three/echo/ring/pitch/transfer/list/click/arms/twins/exchange/CURRENT_GATE.md). On the [512 settings](RELAY_SQUARE.md) no single relay's new signed entries determine the full count at 40. Exactly two pairs suffice, **8 with 23** and **8 with 10**. Even all six increments together can miss the answer at 19. One earlier bit at 3 completes both counts.

## Which comparison?

At 23 end an intake with the last consecutive receipt in the group containing sponsor payment $77+4s$ from 40. Repeat at $78+4s$. Take the signed past through each cut, retaining the order at each relay. To find the last included entry at another relay, walk back along each of the two arms of the ring, matching directed occurrences. Keep the later local entry. A path revisiting a station can be shortened there, since returning to it requires a later entry. The two sponsor leaves add no further simple paths.

For each relay retain just the entries added between the cuts, without their absolute positions. Include every signed entry, even those involving the sponsors or 42. A positive number means a receipt from that observer and a negative number an issue to it. These are comparisons on pooled records. They need not all be available before the outcome. For a strictly local comparison see [the stopping test at 8](RELAY_SQUARE.md).

Let A be the new word at 23 and B the one at 8. Let h count the signed entries at 3 included at the **first** cut. This is an observer's own entry number, without any rate assumption.

## A finite reader

Predict the count of 19 delivered at receipt $41+2s$ of 40 as $r+2s$.

* With B empty set r to 37 if A includes a receipt from 10. Otherwise use 39.
* With B nonempty set r to 38 if B has no receipt from 3 or its first such receipt precedes the second payment to 19 in B. Otherwise use 39.

For 19's receipt $42+2s$ predict a count of $40+2s+Z$ from 40. Set Z to one if any of these tests pass, zero otherwise.

1. r is 37.
2. A consists of exactly the four entries $-40,10,38,40$ in any order.
3. A consists of exactly $-40,38,40$ in any order, B has nine entries and h is odd.

The raw-count rule was selected on the square and checked unchanged on all 1,004 earlier settings, including shifts and grant controls. The three tests for Z are retrospective. All 1,516 joint comparisons pass, with the overlaps described [here](RELAY_SQUARE.md). These are finite identities for the menus. No distribution of preparation choices has been assumed.

## Why retain the early bit?

The square has 21 different B words. Each determines whether r is 38. Distinguishing all three values of r fails at every individual relay. Among the 15 pairs the two listed above have no conflict. All six new words together give 73 distinct records. Two have conflicting Z.

At ordinary priority compare zero-based rows 167 and 231. Repeat at reversed priority with 423 and 487. At fixed priority the six words agree. Both sponsors' reports, after subtracting the offsets used above, give $(r,Z)=(38,0)$ versus $(38,1)$. The earlier entry count h is 114 versus 115. These examples exclude every deterministic function of the six words alone. The displayed rule uses just one additional bit, so the worst-case extra information required in this representation is exactly one bit. A setting label or earlier local information would change the test.

## The same readings in the clock comparison

For the [reversal at 8](EXPANDED.md) the original path sums on the two settings are $(1,2)$ and $(0,0)$ with gross counts $(3,6)$ and $(0,0)$. Over the entire square, all 16 occurrences of $(1,2)$ give $(r,Z)=(38,0)$ and all 48 occurrences of $(0,0)$ give $(39,0)$. A formula normalized by the squared length of the two-component vector has no value on the latter inputs. The observers still get a definite reading. These sums identify the two classes on this menu. Inferring a gravitational response needs a [separate source comparison](RETURN_HOLD.md).

Run **python3 -IBS current_words.py** for the [path and record checks](current_words.py).
