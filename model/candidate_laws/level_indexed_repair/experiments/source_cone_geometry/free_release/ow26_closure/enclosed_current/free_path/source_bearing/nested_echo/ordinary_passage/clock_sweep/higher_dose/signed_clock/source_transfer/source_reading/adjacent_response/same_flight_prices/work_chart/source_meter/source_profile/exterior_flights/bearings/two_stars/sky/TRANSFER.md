# Does 18 keep the same ruler when the reference arrives?

**2a and 2b · Same [two-emitter test](README.md), three later
receipts.** Continue the original eight releases on one journal.
Take fresh copies at the first receipt of the reference and at
the two receipts of pair four. Keep the 2,880-grant survey from
the first target. The [forecast](TRANSFER_PLAN.md) fixes all
dates and tolerances. The identities of the signals were already
known.

At 58, the 7 to 35 squared work range on the 3,3,0 arm exceeds
the one on the 4,1,1 arm by one count in 8,640. The other five
ranges agree. Those five fix both angles to 9. At 64 and 65
all six ranges agree across preparations. The largest differences
below use the corresponding first target on each arm.

| Credit at 18 | Incoming signal | Angle 7 to 9 | Angle 35 to 9 | Largest squared range change in counts of 1/8640 |
|---|---|---:|---:|---:|
| 58 | First reference via 9 | 78.128° | 75.502° | 4 |
| 64 | Fourth target via 7 | 78.132° | 75.521° | 5 |
| 65 | Fourth reference via 9 | 78.122° | 75.520° | 4 |

All 54 comparisons meet the six-count allowance. All 18 angular
comparisons meet the 0.2° allowance. The largest change is less
than 0.017°. The routed replacement is a repeatability control.
These numbers describe variation under the selected programs.

For the first pair the contact change in the target survives
a nearly unchanged ruler. For pair four, both preparations
give the same target direction relative to the same reference.
Keeping the apparatus stable does not make a change of path
persistent. The named contacts supply a local frame. A common
rotation of all three axes between receipts preserves every
reading in this survey. Testing orientation relative to an
independent transported direction is a further experiment.

Run **python3 -IBS transfer.py** for the [receipt comparison](transfer.py)
against the [earlier train](../repeated/books.json.gz) and [new
surveys](transfer.json.gz). The [native replay](transfer_native.py)
uses **python3 -IBu transfer_native.py** with the simulator build
and NumPy. It checks both service orders and every intervening
payment against the existing eight releases on each arm.
