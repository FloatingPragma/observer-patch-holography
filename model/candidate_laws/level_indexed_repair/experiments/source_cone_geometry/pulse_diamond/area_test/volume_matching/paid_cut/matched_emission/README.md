# One marked payment reaches 724 on just one placement

Home 434 pays home 503 on ticket **(434,1,689)** at its own entry 4131, credit 2064. On both source placements, 503 receives it at entry 4166, credit 2082. Put a single mark on that payment. Later, home 724 receives the same ticket from 813 on both placements. It reads the mark on placement 10 and a blank on placement 11. Home 66 independently receives the mark on both.

| Named observer's dated record | Placement 10 | Placement 11 |
|---|---|---|
| 724's enrolled receipt from 641 at 3874 / 1936 | Original cut ticket | Same ticket |
| 724 hears from 813 on (813,1,643) at 3878 / 1938 | Mark present | Blank, with no marked arrival through clearance |
| 66 first hears the mark on (43,2,658) at 3930 / 1964 | Mark present | Mark present |
| 66 hears back from 45 on (45,0,646) at 3934 / 1966 | Mark present | Mark present |

Entries and credits are personal. The two receipts at 724 are four entries and two credits apart on each placement. The changed reading is which emission can reach a particular paid receipt. A clock delay, transverse distance or physical area would require its own measurement. [Receipts and controls](records.json)

**2a · Source and control.** Use the same bounded Level 202 opening 1501, source placements 10/11 and the same eleven-plus-ten probe as the [four-reporter experiment](../README.md). That experiment found a different payload on 724's receipt after 434 recorded a different action on each placement. This control enrolls all seven common outgoing tickets from 434, one at a time, plus an unmarked trial on each placement. Six emissions have matching personal entry and credit. Only (434,1,689) changes the answer at 724. Five emissions deliver a mark on both placements, and (434,0,690) delivers it on neither. All seven reach 66's pulse on both. Each blank run has zero marked receipts. [Frozen detectors](PLAN.md)

**2b · Where the records differ.** A copy returns to 434 from 371 on (371,2,688). On placement 10 the return precedes 434's payment to 381 on (434,2,690), so that payment carries the returned copy. Placement 11 reverses those two actions, and the payment to 381 carries a blank. Injecting the mark on the payment to 381 itself makes it reach 724 on both placements. In the recorded forward order on placement 10, removing either the return or that subsequent issue severs every path from 503’s enrolled receipt to 813’s payment. On placement 11 no such path exists. This distinguishes availability of the copy at emission from later delivery along that route.

**The finite implication.** For a one-packet mark on ticket $s$, its recipient stores it on receipt. Every observer copies stored marks onto subsequent payments. Thus another ticket $t$ carries the mark exactly when the receipt of $s$ can reach the issue of $t$ through personal journal order and forward paid transfers. The originally marked issue is the base case. Induction in this finite order proves the claim. The reader checks it against every actual outgoing label and the matching recipient on all sixteen trials.

The native detector adds the mark only to the enrolled outgoing packet and its paired receipt. Future issues from 434 use ordinary copying. The adapter supplies this instrumentation in a temporary build. All paid actions in every home reproduce the original native journals after stripping the mark. From this folder run `python3 -I -B measure.py` to repeat the native trials (NumPy and a C compiler), and `python3 -I -S -B verify.py` for readback from the saved books. [Detector](measure.py) · [Reader](verify.py)

Two emissions through a [single door timed against a second train](pulse_intervals/README.md) reach observer 564 three or four of its own receipts apart. The final test mark arrives from a different paid contact and coincides with the last reference mark on placement 11.

[Six launches on one cut](bundle/README.md) separate a change at 444 from the response of the other two receivers. [The return trial](bundle/return_report/README.md) delivers that distinction to 45 and 66.
