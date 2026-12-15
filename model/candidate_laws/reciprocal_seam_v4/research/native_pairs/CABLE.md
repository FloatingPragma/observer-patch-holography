# How do the two ordinary releases compare with the store?

## One stock and its reference

Let q be the measured charge in thirds. A and B book a
[v4 sector](../../dynamics.py) with one single, a vacancy and
outward readings f and −f. Sending the stock changes A's reading
to f−q. The [calculation](cable.py) includes the electric squares
of the idle cables. After removing the common initial price,
the generator in the two physical positions is

    M = g(I−X) + diag(0,d),   d = ((f−q)²−f²)/108,   g = π/4.

X exchanges the two positions and their associated currents.
On the lower q = −3. The second cable starts at q−f.
Moving the same stock there gives the difference −d.
The experiment specifies these two backgrounds for each
charge sector. A superposition of five different charges is
tested on the first cable at f = 0, without choosing its bias
by the label.

A neutral upper and vacancy on a separate link give the two
signs of X without an electric difference. The even flag has
zero price and the odd flag costs 2g. Use one odd flag on
the first cable and the parked stock. Use no odd flag on the
second cable for a single. Apply Z = diag(1,−1) before and
after a second-cable exposure. Such a sign can be booked by
a controlled full swap of a separate odd neutral pair. It
requires coherent control by the tip occupancy.

The first cable costs 2gI+M. Since ZXZ = −X, the second
costs 2gI−M. Both differences from storage have the required
signs. No negative work term was assigned to an individual
release. The held and active initial squares must be included
before this subtraction. Changing only the reference price
would change both comparisons with storage.

For the lower at either tested field d is positive. Write
w² = g²+d²/4. The two prices above storage at the first
sign are g+d/2 ± w. The lower price m has tip weight
(1−d/(2w))/2. The neutral upper has d = 0 and zero
minimum. These are functions of the [contact](../../SPEC.md)
and the chosen field. A charge parked on a different link
can have a different comparison.

## Both ends occupied

Book three independent neutral pairs per cable. The table
gives the number of odd flags. The rest are even.

| Number of lowers | First cable | Second cable | Relative first price | Relative second price |
| ---: | ---: | ---: | --- | --- |
| 0 | 0 | 0 | 0 | 0 |
| 1 | 1 | 0 | M | −M |
| 2 | 3 | 1 | 2g+d | −2g−d |

On a double, both ends carry identical lowers so the bare
exchange acts as identity. The tip is filled, so the final
electric difference is still d or −d. Subtract the cost 4g
of the two corresponding parked stocks. The table then gives
the trace of the single-input price with the proper sign.
Exponentiating gives the determinant of the one-occupant
unitary. Omitting the double's additional odd flag costs
π/2 of phase in one comparison. This conditional flag is
a supplied interaction.

Equivalently, the single-cable operation on two ordered
modes acts by one on the empty word, the ordinary unitary
on a single and its determinant on the double, after
reference correction. It therefore agrees with propagation
on alternating columns. For the neutral mixer the determinant
is the phase of its odd flag. A permutation of occupied
seats additionally needs the [fork interchange](../turn_pairs/OCCUPATION.md).
The [explicit comparison](sites.py) visits all 20 three-stock
and 15 four-stock words on the selected spatial and orbital
columns. At 37 visits the probabilities agree with the
squared minors within 2 × 10⁻¹² in total variation.
Idling the fork changes the two distributions by .325816
and .389737. Compression here uses the prepared low input.
The leakage norm per charged visit is below 2 × 10⁻¹¹.
The arrival measurements retain both orbital columns.

## Closing the electric paths

A [five-seat routing test](routing.py) uses two seats per
sign and one store. Each sign receives its two inputs by
separate feeds to the same home. The order of deliveries
depends only on how many stocks enter that cable. Every
feed uses the [two-link wires](../turn_pairs/OCCUPATION.md)
with readings −1 and −2, preserving the total square bill at
their ends. To fill both positions send the first lower
onward to the tip before the second enters. For a single
use the same feeder whichever end will be occupied.

A release preserves the number on each cable. After the
release undo the booking corresponding to the outgoing word.
Both possible positions of a single have identical feeder
records. Keeping a separate mark of its incoming position
would destroy that equality. The test checks the reciprocal
copies and divergence changes, all idle field prices and the
return of each link for the 72 possible incoming and outgoing
word pairs at each bias. There are 172 links and at most
three gateways per holder in this example. The path test
concerns electric routing. It does not derive the coherent
controller or the work of erasing a discarded record.

## The five-input delivery control

Use the positive cable and retain all four held stocks and
their field phases in the [original experiment](../../CELL.md).
Every input has one active single. Its neutral reference is
the same odd pair and two even pairs. Their evolution is
independent of label and position. Thus the encoded map on
the original registers tensored with any quantum reference
is the original map times a common phase. The store cancels
that phase. The test checks both columns before discarding
any auxiliary information.

At 1, 2 and 27 comparisons the five pairs of amplitudes
agree on all 60 oriented placements. The original filter at
count two gives success .997188556, refusal .002228307 and
absence .000583136. The largest error across 120 charts,
157 trials, 24 signed blades and two arms is below 5 × 10⁻¹².
The raw, corrected and joint ranks are 9, 10 and 12.
This comparison does not expose a coherent choice of
charge-dependent second cables to the five-input reader.
