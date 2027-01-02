# Two alternating readings can have the same price as one

**2a · OW-03 and OW-30.** On [opening 1744](README.md) the pair gives two distinguishable pulses per turn. Move the primer before BA and only the second class remains. Observer 13 can still distinguish this preparation from B alone. A second comparison shows why even the detailed pulse records can give the wrong work.

## Keep the two readings apart

Keep the same instruments and retain which test fired. At 11, call `++12+++` L and `+20+++1` R. At 18, call increases of four then three in the credit reports L and an increase of five R. Neither observer needs the other’s classification. Matching payments by ordinal gives the same class at both ends on all 1,016 pulses in the [signed trials](books.json.gz), including the controls and both receipt priorities.

At 13, one of the two listeners that price the job, count personal issues between receipts 31 through 43 from 22. The twelve gaps repeat a triple. Compare triples up to cyclic rotation, retaining their direction. This additional test was chosen **after** examining the records.

| Preparation | Extra bids before the probe | Pulse classes in order per turn | Gaps at 13 |
|---|---:|---|---|
| Blank | 2 | None | 3, 3, 6 |
| A | 1 | L | 4, 4, 4 |
| B, AA or BB | 1 | R | 4, 4, 4 |
| AB or BA | 0 | L, R | 3, 5, 4 |
| Primer before BA | 0 | R | 3, 5, 4 |

The pair gives a pulse every six issues at 18. **The same class returns every twelve issues**, just as on a single. A six-issue shift changes what the detector reads. With the primer first, BA keeps the R readings at issue 127 and every twelve thereafter in the tested window. The L readings at 121 and every twelve thereafter disappear. The source records and gap sequences therefore distinguish a missing L from replacing the pair with B. They leave open whether one physical oscillator with two different responses or two signals generate the alternation.

## Same pulse records, three bids apart

Keep the primer after preparation and load 240 at each reserve including the primer. Of the [1,483 ordered starts](README.md#controls-and-selection), just three pairs in either order give the double rate on both clocks in the four-turn test. All six alternate L and R.

Compare (13, 34) with (29, 30). Under both priorities the following records agree entry for entry, numbering from release at one.

| Observer | Identical data | Inclusive range |
|---|---|---|
| 11 | Every signed posting including door or payer | 94–1,069 |
| 18 | Every signed posting including door or payer | 72–872 |
| 18 | Own issue count and 11’s reported credit count on each direct arrival | 17–178 |

Yet the probe at 26 gives (1, 3) receipts at (13, 16) on the first and (3, 3) on the second. The first needs **three** extra bids. The [price search](../read.py) excludes zero through two and bids at 2, 7 and 19 suffice. The second needs zero. Thus every rule using only the listed pulse records must miss at least one price. Earlier and later records differ.

Observer 13 sees (4, 4, 4) on the first and (3, 5, 4) on the second. Its extra reading successfully predicts which bare probe succeeds on this pair. The calibration has limits. The equal gaps no longer imply exactly one bid. Grant 10 alone gives (3, 5, 4) yet both listeners get zero. The pair (8, 14) succeeds with (2, 5, 5) and no pulses. Identifying work from a period alone fails here. Electron identity, an independently calibrated matter phase and dispersion remain open.

Run `python3 -IBS detector.py` for the archive check and independent calculations. With simulator dependencies, `python3 -IB detector.py --native` also repeats the additional discharges and bare probes in both orders of traversal under both priorities.
