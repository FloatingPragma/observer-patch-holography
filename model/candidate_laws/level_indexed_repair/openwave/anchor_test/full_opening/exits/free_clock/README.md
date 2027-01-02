# The first return is shorter

**2a and 2b · OW-03, on the [two-listener job](../TWO.md).** At opening 1744 one 108-payment window of a single pulse pays each directed working contact exactly once. The whole flight makes 119 working transfers and one terminal payment. Ten consecutive payments recur in order. At the next handoff, 33 pays collection instead of 20. A local counter can complete a turn without this distributed return.

[Signed books](../two.json.gz) · [Exact replay](read.py) · [Free handoff rule](../../../../free_persistence/README.md)

Number the transfers from 1 following the launch at 26. Each working recipient is the next payer. Matching both signed entries orders this flight without assigning a duration. In the [paired preparation](../TWO.md) compare the interval from one receipt on a directed contact to the next on the same contact. Retain each of the eleven repeated contacts.

* At 25 the first and next receipts from 26 are transfers 1 and 105. Between these readings, counting the second payment, **104 distinct working contacts** occur. Only 25 → 32 → 21 → 32 → 25 is missing.
* At 8 the first and next receipts from 25 are transfers 2 and 110. In that interval **all 108 working contacts** occur exactly once. This remains true for the nine following comparisons through transfers 11 and 119, both 24 → 33. The next payments by 33 differ, 20 first and then collection. These ten overlapping windows witness one lap.
* If the interval from one receipt to the next along the chain is a fixed positive cost of the directed payment that ends it, **the first return is strictly shorter than every other return** by the sum on the four missing contacts. The other ten agree exactly. No equal hop duration is required. The comparison assumes the durations can be added in common units.

## Which duration assumption matters?

Allow a positive, repeatable delay $d(a,b,c)$ between receipt at $b$ from $a$ and the next receipt at $c$ from $b$. All ten long intervals contain precisely the same triples with the same multiplicities. Against the short interval, the only change in their sum replaces

`26 → 25 → 8` by `26 → 25 → 32 → 21 → 32 → 25 → 8`.

The replacement contributes five consecutive triples instead of one. If $d(a,b,c)=h(a,b)+f(b,c)$ with positive receiver handling and directed flight times, the original handling at 25 and flight to 8 cancel. Four extra handlings and flights remain. Thus the inequality holds even with arbitrary payer dependence of the handling time.

If handling may depend jointly on the incoming and outgoing contacts, give the direct triple cost five and every other triple cost one. This fixed rule gives **all eleven intervals equal duration 108** in its own arbitrary units, with exactly the same ordered payments. A positive flight cost of half a unit is compatible with both delays. Independent timing of the direct and indirect passages would distinguish the two accounts. This comparison only tests whether the first returns on all repeated contacts can share a period.

## Could the detector's counter identify the lap?

The three receipts and three issues at listener 13 restore its next door. Yet at opening 1953, 13 starts at the same credit 93 and writes exactly the same six signed entries on the paired probe without any lap. At 2218 the corresponding control works for 16. These are separate controls. They leave earlier books unrestricted. Neither listener's probe word and initial credit alone identify the lap.

Use the 114 eligible pairs. Verify each blank, two singles, pair and two duplicates from the complete Level 0 survey. Only paired launches at 1744 and 519 show a lap. The [circuit comparison](../lattice/README.md) explains which starting doors allow one. At 519, transfers 6–19 recur at 114–127 before 35 pays collection. This is a retrospective comparison of free paths with the same pulse and no later intervention. It measures no oscillation at the quiet sites before the pulse or frequency tied to the work calibration.

[All 38 clocks](BOUNDS.md) give a tighter timing test using the same probe and two paid signals.

Run `python3 -IBS read.py` here.
