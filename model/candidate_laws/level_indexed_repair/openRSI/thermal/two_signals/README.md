# Which signal reached observer 23 first?

**2a and 2b · OW-27 · bounded Level 202 opening 1486.** Observer 23 receives two different marks, one from 19 and one from 40. A change in earlier purchases changes both the order and the final contact of the signal from 19. The [plan](PLAN.md) records how the paths were selected. This reproduces a known contrast on the native service.

## Two readings on one receipt clock

Start at the [specified doors](PREREG.json) with fresh books and two distinct marks. The reader verifies that both earlier openings can reach these doors. Give one unit at a time to the three buyers in the first column, clearing each purchase. The local histories at 19, 40 and 23 agree across preparations before launch. Fund 19 once. After it sends to 8, fund 40 once and then once after each of its first two issues. Only the third sends the pilot to 23.

| Earlier purchases | 23's first receipt | 23's second receipt | Path of the mark from 19 |
|---|---|---|---|
| A · 38,38,8 | 19 via 38 | 40 direct | 19 → 8 → 21 → 38 → 23 |
| B · 3,21,3 | 40 direct | 19 via 10 | 19 → 8 → 21 → 38 → 21 → 8 → 3 → 10 → 23 |

Each mark arrives alone. No pair of receipts competes in the same intake in these runs. Reversing either worker traversal or priority gives the same comparison.

**Control.** Give 40 all three units at the first trigger. Its mark wins in both cases. The later payment still switches contacts but now carries both marks. Removing marks preserves the contacts. Disabling relay of marks in the reader removes the signal from 19 while preserving the direct pilot.

## What follows about delay?

In a proposed timing comparison let $T$ be the whole trip from 19 including relay stops, $E$ the interval from the launch at 19 to the pilot dispatch at 40, and $P$ the pilot trip. Let $g_A,g_B$ be the two positive gaps between receipts at 23 in the respective runs. Subtracting the two observed arrival orders gives

$$
T_B-T_A=(E_B-E_A)+(P_B-P_A)+g_A+g_B.
$$

Thus repeating both the launch interval and the pilot duration would certify a longer total trip in B. The order alone gives no numerical duration.

**Flat control.** Place 8, 21, 38, 23, 10 and 3 around a regular hexagon. Extend a radius by one edge at 8 to 19 and at 23 to 40. Every working link has the same length. The [replay](headline.py) assigns each delivery 50 arbitrary units. It separates service opportunities by 100, offsets issues by three times the sender's priority rank plus the issue index, and verifies the local order at every contact. With ordinary priority the two target arrivals have example dates 468 and 856 and the pilot arrives at 671 in both arms. The dates are a possible accounting of the books. No observer reads these numbers.

The route and the final link change on this flat arrangement. The detector records which neighbour paid. To infer gravitational bending and a propagation delay would require independent bearings for a freely propagating signal and bounds on handling and pilot timing, with the same measured source.

## Reproduce

Run `python3 -IBS headline.py` here to verify the [signed histories](records.json.gz). Use the repository environment with `python -B acquire.py` to compare both native traversals to the same records. The prepared books, labels and grant triggers are supplied apparatus.
