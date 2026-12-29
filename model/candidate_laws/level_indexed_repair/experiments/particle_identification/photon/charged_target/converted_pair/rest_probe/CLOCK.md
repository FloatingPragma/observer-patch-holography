# Timing the optical catch on observer B's clock · OW-02, OW-03

**How long can X retain the optically delivered unit of work?** On the same catch used for the [return-work measurement](README.md), B can bracket five intervals on its own receipt clock before X pays again. Six preparations give zero through five B intervals, yet X and its three neighbours have identical paid-event books through X's response at a fixed initial door. An observer who can compare B's notebook gains a timing measurement that those four notebooks alone cannot supply.

[Three-frame Collider replay](https://ldc.floatingpragma.ai/?view=openwave&experiment=x-hold-clock)

## The two marks on B's clock

The optical pulse starts at 1940. Depending on its launch sense, it makes 5,167 or 5,169 transfers before the cleared catch. D (32676894) pays X (32676889). This is X's first receipt. X then has one spendable unit. R (32676866) and L (32676876) are its two other neighbours. Every contact below is verified at both working ends from a debit and its matching credit.

1. **Opening mark.** Give D one new grant. D pays B (32676891). B receives this mark on its third credit. D's issue to X precedes its issue to B in D's book. Thus the catch precedes the opening mark.
2. **Closing mark.** Once the opening grant has cleared, give successive single grants to B or T (32676884), allowing free clearance after each. B eventually pays D, and D immediately pays X. B can identify this closing issue and its own credit count when it made it. X receives its second credit and pays the initially selected R or L. The closing mark therefore precedes the end of the hold.

X has no intervening receipt, issue or admission. R also has none before the closing payment into X. The difference between B's two local clock readings is a lower bound on how long the work remained at X, expressed in B's receipt intervals. A difference of zero means B recorded no intervening credit.

| First grants to B | Following grants to T | B credit at opening receipt | B credit at closing issue | Elapsed B receipt intervals |
|---:|---:|---:|---:|---:|
| 0 | 7 | 3 | 8 | 5 |
| 1 | 6 | 3 | 7 | 4 |
| 2 | 5 | 3 | 6 | 3 |
| 3 | 3 | 3 | 5 | 2 |
| 4 | 1 | 3 | 4 | 1 |
| 5 | 0 | 3 | 3 | 0 |

The first three programs use the same seven grants and give three different elapsed readings. A grant to B becomes an admission at B. Only a neighbour's paid arrival advances B's receipt clock. As a further control, twelve grants at 32676979 give B five intervals. The intervening payers are T, T, T, F, T, where F is 32676874. Seven grants at T yield T, T, T, T, F. Both reach the same closing contact. The results repeat on both launch senses, both prepared exit doors and both simulated collar widths.

## What can X and its neighbours tell?

All seven programs begin from a copy of the same capture and opening mark for a fixed launch sense, collar and exit. Compare the complete native issue and receipt bytes accumulated at D, X, R and L through X's next issue and its matching receipt. These bytes include the port, direction and packet labels. The capture is unmarked. The extra entries after the opening mark are as follows.

| Reader | Ordered new entries through the response |
|---|---|
| D | Receives from B, pays 32676893, receives from B, pays X |
| X | Receives from D, pays the prepared exit |
| Prepared exit (R or L) | Receives from X |
| Other exit | No entry |

The opening books, complete byte prefixes and hence all four local debit and credit counts agree across the seven programs. The code cuts each local book at its last event through the paired X payment. A subsequent payment by the exit on the same freely clearing grant lies outside that comparison. Changing X's prepared door swaps the observed payee, confirming sensitivity to a real change in the response.

For the six B/T programs, any reader given these four paid-event books gets the same input for six different elapsed readings. If each program is chosen equally often, its best chance of naming the exact elapsed count is **1/6**. Even a real-valued estimate has a worst-case absolute error of at least **2.5 B intervals**, since the same estimate must cover both 0 and 5. B's extra notebook resolves the ambiguity directly.

This establishes a timed persistence measurement for the same optically prepared catch whose rest work was measured. The response measured here is X's prepared exit direction. These records leave a phase invisible to that direction possible. A frequency-rigid rest oscillation, its energy–frequency calibration and an independent inertial mass remain open. [Earlier clock experiment on a different resting preparation](../../../../energy/storage_clock/README.md)

## Reproduce

From this directory run `python3 -IB clock_hold.py` with the reference-law environment. It reacquires the optical launch, checks matching bytes at both ends of every working contact, compares both widths, and verifies all 28 archived rows. Each row lists launch sense, exit, funding program (initial B grants, later donor), grant count after the mark, B's opening and closing credits, intervening payers at B, and the chain of final contacts. The photon suite also runs this acquisition with `verify.py --native`. [Native acquisition](clock_hold.py) · [Per-shot readings](clock_readings.txt)

[R can receive both of B’s time marks locally](phase_survey/README.md). A second paid route delivers the opening mark. Late deposits reproduce the two reports when X stays vacant during the interval.
