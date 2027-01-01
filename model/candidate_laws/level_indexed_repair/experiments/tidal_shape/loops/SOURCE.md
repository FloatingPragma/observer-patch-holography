# When does a change at 12 imply different travel times?

**2a and 2b · Bounded Level 202, seed 1477, q97.** After the
free release from 7 on the [two source preparations](../../source_cone_geometry/free_release/ow26_closure/enclosed_current/free_path/source_bearing/nested_echo/ordinary_passage/clock_sweep/higher_dose/signed_clock/source_transfer/source_reading/adjacent_response/same_flight_prices/work_chart/source_meter/source_profile/exterior_flights/bearings/two_stars/README.md),
18 has credit 57 on both. Keep the reference release from 20
untouched. On copies give observer 12 two extra units with no
other purchase. The first receipts from 12 at 5 and 27 change
**causal order**.

| Grants at 5, 12, 25, 35, 27 | First causal chain through both receivers | New receipts from 12 at 5 | At 27 |
|---|---|---|---|
| A · 3,3,0,0,0 | 12 → 27 → 12 → 5 | 1, 4 | 1, 2, 5 |
| B · 4,1,1,0,0 | 12 → 5 → 0 → 5 → 12 → 27 | 1, 3, 6 | 1, 2 |
| C · 4,0,1,0,1 | 12 → 27 → 12 → 5 | 1, 4 | 1, 2, 5 |

The chains select matched issues and receipts. A separate
dispatch to 25 occurs in both initial visits. The numbers are
receipt ordinals on the receiving observer since the cut. On
A the opening credits at 5, 12 and 27 are 152, 152 and 104.
On B they are 151, 153 and 104. On C they are 151, 152 and 103.
These are different histories even where the new words agree.
No elapsed-time convention can reverse the witnessed dependencies.

A [two-way clock bound](EXCHANGE.md) also uses the replies.
For the two-unit continuation at least one observer needs
a receipt gap more than twice another on any strictly
causal comparison schedule, even with variable transit times.

## Repeat with the same twelve payers

The [earlier survey](../../source_cone_geometry/free_release/ow26_closure/enclosed_current/free_path/source_bearing/nested_echo/ordinary_passage/clock_sweep/higher_dose/signed_clock/source_transfer/source_reading/adjacent_response/same_flight_prices/work_chart/source_meter/source_profile/exterior_flights/bearings/two_stars/repeated/intervals/turns/README.md)
had different payer sets. We [reserved](SOURCE_PLAN.md) a
repeat on the six observers around 5 → 12 → 27 → 46 → 31 → 14
→ 5 plus their direct neighbours. Give each of the twelve
seven units. This purchase is separate from the two-unit
release above. Each of the six observers repeats three issues
and three receipts twice. The two complete turns match the
earlier survey on all three arms. Removing the six outside
payers breaks the two-turn comparison at every station.

Only 12 changes its order within these turns. It always hears
from 5, 25 and 27 in that order. On A and C it pays 25, 27
and 5. On B it pays 5, 25 and 27. This is enough for a timing
test even if the six observers have different clock shapes.

## Which calibration would force a circulation difference?

Count the transit duration of each directed payment from issue
to receipt. Sum around the indicated circuit and subtract the
reverse sum on the **same** two-turn survey. Call the result
$D$. The participants compare separate payments, with no
assertion that one payment made the entire trip. For previous
and next neighbours $p,n$, a station contributes

$$
 [R(p)-R(n)]+[I(p)-I(n)]
$$

where $R$ and $I$ are the local dates of receipt and issue to
the named neighbour on the first matched round. This follows
by collecting endpoints of the directed durations. Each
observer's arbitrary time origin cancels.

For a specific transfer hypothesis suppose each occupied turn
repeats with a positive period and each directed delivery takes
the same duration on both repetitions. Then every edge equates
the two periods in common units. Normalize to one turn on
each preparation. Assume the three issue positions and three
receipt positions **at each station** keep their local spacings
across the source change. Call the increasing dates of 12's
three issues $I_1,I_2,I_3$. The other five contributions and
12's receipt term cancel. Therefore

$$
 D_A-D_B=(I_3-I_2)-(I_1-I_3)
        =(I_2-I_1)+2(I_3-I_2)>0,\qquad D_A-D_C=0 .
$$

The strict prediction requires no common six-slot shape across
stations. In particular a reciprocal transit assignment on both
arms contradicts this calibration. The same local computation
predicts that the sum of the two directions on link 12–5 grows
by $I_3-I_1$ from A to B, while on 12–27 it falls by $I_3-I_2$.
All times here are fractions of the comparison period.

## A calibration that reverses the inference

The issue positions can even be held fixed. Use a period of
4,000 arbitrary units. Odd stations pay at 0,1,2 and even
stations 2,000 units later. Write $i_u(v)$ for the zero-based
issue position of neighbour $v$ at $u$. After the opposite
lane's issue block starts, date the receipt at $v$ from $u$
at offset

$$
 1000+8(u+v)-t\,i_v(u),\qquad t=0,1,2 .
$$

The address numbers merely construct an ordered witness.
Every local issue and receipt order is preserved, every
transit is positive and the dates repeat. The transit time
is that offset minus $i_u(v)$. At $t=1$ each link is reciprocal.
The three values of $D_A-D_B$ are $3,0,-3$ in these units.
The latter two choices move the receipt spacings at 12 as
its starting door changes. They violate precisely the transfer
hypothesis. These witnesses cover the six readers' occupied
turns and internal links.

Thus the next comparison is at 12. Independently relate the
interval between its first and third incoming receipts to the
outgoing spacings across the two starting doors, and check
the other five observers' local intervals for drift. A change
of that incoming interval can cancel the entire predicted
contrast. This is an instrument test. It does not identify
a gravitational source, a rotation or a light ray.

Run **python3 -IBS source.py** to reconstruct every compact
word in the [nine continuations](source.json.gz) and verify
the coefficients and controls. Run **python -IB source_native.py**
in the reference environment to regenerate both service orders.
