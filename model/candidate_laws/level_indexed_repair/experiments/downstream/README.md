# What the next station hears from the moving unit

At station 18's credit **92**, its incoming payment from station 31, side 2 ticket 27, carried one of two reports. The reported Ada and Bea clocks were **(100,98)** for an original release at 35 and **(98,96)** for a release at 28. Before reaching 18 the two flights had already passed the same first detector, station 31. Station 18's own retained clock pair then read (100,98) or (98,97). Its independent receipt distinguishes the two origins while the original unit is still identifiable. Both preparations used the same paid route and had yet to return to either donor. [Registered comparison](PLAN.md) · [Original single-unit flights and individual local books](flights.json.gz)

## How far the distinction travels

On the held whole Level 0, seed-1597 opening, B's first payment goes to A. Compare releasing there at B against granting directly at A. The earlier experiment enrolled the first neutral receiver R from its cold bank and the independently calibrated parked scalar parity. This follow-up enrolled **all 36 working residents other than B and A**. Its window begins at the common A→R dispatch and ends when the single unit first reaches B again or is collected. Count all named residents, including those with no entry in that window. The aligned histories are finite and overlap between comparisons. [Original commissioning, scopes and positive controls](../../openwave/README.md)

| Native single-unit measurement | Opposite parked parities | Equal parked parities |
| --- | ---: | ---: |
| Enrolled source comparisons | 15 | 15 |
| Matched transfers in the windows | 328 | 206 |
| Comparisons with identical measured books for the entire neutral coalition | 11 | 2 |
| At least one neutral station beyond R could distinguish the two books by the end of the window | 4 | 10 |
| Another neutral resident physically received different clock reports **before any return to A or B** | 4 | 8 |
| Comparisons in which any payee or directed issue ordinal changed before reaching B | 0 | 0 |

Four opposite-parity pairs produced a report that another detector could read. Two of those next receivers already held later values for both reported clocks and therefore stored the same pair after the receipt, despite physically receiving distinct packets. The 35/28 example above retained a difference at 18. A second informative example starts at 37 or 26. Station 4 heard different reports and retained different values. A later receipt at 18 also carried different clocks, although its resulting local clock pair agreed. A statement about what remains available after the payment must specify whether the listener records the incoming packet or reads only its merged clock register. Every compact ordinary word and its direction still agreed between the two trials. [Acquisition and explicit observer projection](flow.py)

In eleven opposite-parity cases, even pooling all 36 residents' measured books gives exactly the same observations for both sources. The strongest such window aligns 51 paid transfers after releases at 22 or 35. Twenty-four neutral residents were visited. Four of the eleven windows continue through collection. In the other seven, a later debit from the original upstream station lies outside this comparison.

**Finite reason for equality.** After B first pays A, the only local paying direction changed relative to a direct grant at A is B's. The unique moving unit, the funds at every working station, and every direction outside B now match. Each debit until the return to B therefore has the same source, door and destination. This does not require a clock or a statistical assumption. At a neutral resident every local clock subsequently counts the same own payments. For the richer measurement, suppose A is an ordinary station outside the two designated clock owners, all five source labels have already joined there and across the instrument, and the first A→R packet is identical in both arms, including all pages and the two reported clocks. After that dispatch all station message contents outside B agree. The extra receipt in A's own history changes its local count but a non-owner transmits its latest *known Ada/Bea counts*, not its own credit as a third clock. Equal subsequent messages give equal merged pages and clock reports, equal outputs, and equal neutral receipt records by induction through the window. Any deterministic decision from those residents’ pooled observations must agree. The induction concerns the measured operations and this observation window. The original donors can distinguish their own funding; a new instrument reading additional source history would have a different domain. [Native packet update](../../service.c) · [Independent clock and transfer checker](check.py)

## A loaded detector can make the difference reach a new payee

Use the four first-gate clock differences identified in the earlier single-gate study. Give R one reserve unit. Its sensor compares the received Ada/Bea clock pair with the calibrated earlier pair from A. If they differ, it releases its reserve just after its next ordinary debit. The comparator and reserve are supplied apparatus. The following payments and reported books are generated by ordinary v0.1 service. A closed grant gate receives exactly the same incoming comparison and withholds the reserve.

For B=23, A=20 the incoming contact at 7's credit 91 carried (98,96) with a commissioned reference of (97,95). After paying 2, station 7 released its reserve. That new unit was uniquely followed **7→8→5→16**; another receipt at 16 then made its next spending assignment ambiguous. In the armed run, station 5's first subsequent receipt, at credit **96**, was from **8**. With the same source, the same clock report at 7 and its grant withheld, station 5 instead received from **16 at credit 96**. Both readings were positive local contacts. There was no subsequent receipt at 23 before clearance in the armed arm. The first detector downstream of the extra grant, station 8, had identical compact words in the two continuations; the grant's individual arrival at 8 is affirmative from the paired endpoints even when 8's compact book alone cannot discriminate the arms. [Both clock inputs, with and without the grant](amplified.json.gz)

In all three other changed-clock cohorts the active grant mixed with a second unit before it could fund even its first identifiable debit. No remote payment was attributed to that grant. For each direct-at-A comparison the gate stayed closed, and its measured continuation was identical to the corresponding sham. This tests a disclosed clock-sensitive interaction and a genuine propagated probe response. The equal-parity controls above also transport clock reports, and the evidence supplies no identification of that report with electric charge. [Active native instrument and causal-order check](amplify.py)

## Replay

Run the following commands from this directory.

```sh
python3 -I -B flow.py
python3 -I -B amplify.py
python3 -I -S -B check.py
```

The [single-unit acquisition](flow.py) settles the public whole Level 0 opening from seed 1597, reselects the source pairs from the cold books, compares the [commissioning controls](stamp-controls.json.gz), and regenerates the full flight archive. The [active acquisition](amplify.py) runs all 16 armed and sham native continuations, checks the signed records and causal order, and compares the complete uncompressed archive byte for byte. The reader reconstructs the isolated payments from the [opening records](opening.json.gz), verifies the clocks and copied reports in both endpoint books, and checks the funded, withheld and mixed controls against the archived readings.
