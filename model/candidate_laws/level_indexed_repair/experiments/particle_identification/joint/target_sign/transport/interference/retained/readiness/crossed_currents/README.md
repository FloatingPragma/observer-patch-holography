# A detector reads three target signs during reversal of a paid current

**Observer O identifies the sign at T from two paid arrivals. For each sign its entire notebook stays the same as the independently measured incident current goes from −6 to +6.** The target starts and ends with one resident and the same signed inventory. The result separates the demonstrated sign measurement from a proposed electric impulse on this Level 202 mounting.

## 2a · Change the current while reading the same target

T is 32676884. Its three outlets are A = 32676979, O = 32676887 and B = 32676891. Use the [one-resident target preparations](../README.md). The remote donors can prepare any of three ternary signs at T. An independent set of 85 door reports and the price of T's next job establish the sign, the ready door and the matched one-unit holding. The same three preparations can be made by direct loading as a control.

In each of six successive slots, a chosen donor A or B buys one full turn and pays T once. T issues one ordinary payment. T identifies the donor on each receipt. Define the signed incident current as the number of A→T payments minus the number of B→T payments. The 64 possible orders give all seven even values from −6 to +6 at the same total funding. Each order includes the same six units arriving at T. After six payouts a fresh assay and work price recover the same target sign and holding as at the start.

O also receives a genuine payment from independently funded D = 32676880 at the start of each slot and once to close the last slot. These seven local receipts frame the data. O needs only its own uninterrupted notebook.

| Initial and final sign at T | Pilot slots in which O receives from T |
| --- | --- |
| −1 | 1 and 4 |
| 0 | 3 and 6 |
| +1 | 2 and 5 |

These readings identify the target on all **768** exposures, including direct replacement and both receiver priorities. At fixed target the complete O page agrees under reversed, balanced and doubled nonzero currents. The same held prediction follows from ordinary service. One input lets the one-resident T issue its next door and restore its holding. Its ready door advances once regardless of the incoming contact. Six inputs give two full turns. The three outlets therefore each receive exactly two payments from T. This conclusion holds for any chosen order of the two donors, including choices based on earlier receipts, as long as the funding and per-slot service remain as specified.

## Test a detector that appears to reverse with both signs

On separate copies, one fixed donor sends one, two or three payments, taking two as the zero-drive reference. This changes the amount of work delivered to T. Park unused grants at Z so that every arm still costs 27 science grants. For a second set, use three, six or nine payments about the six-payment reference. Each input is paired with one T payout. The terminal 85-observer survey and work price find one resident at T in every case. Its final signed inventory is the initial sign plus the number of inputs, modulo three. Thus the wider spacing preserves the starting sign at all three settings. Each outlet then receives exactly one, two or three payments, respectively, at every target sign.

Let $M(q,e)$ be a weighted sum of the three outlet counts for initial target sign $q$ and drive offset $e$. A putative bilinear response with independent target and field backgrounds would have $M(q,e)=a(q)+b(e)+Gqe$. Remove both backgrounds by forming

$$D(q,e)=M(q,e)-M(q,0)-M(0,e)+M(0,0).$$

The 144 new dose exposures give these whole-ticket differences for the narrower spacing. The last column is the usual average of $qeD(q,e)$ over the four corners.

| Receiver | $D(-,-)$ | $D(-,+)$ | $D(+,-)$ | $D(+,+)$ | Signed average |
| --- | ---: | ---: | ---: | ---: | ---: |
| A | +1 | +1 | +1 | 0 | −¼ |
| O | 0 | −1 | −1 | −1 | +¼ |
| B | −1 | 0 | 0 | +1 | 0 |

O's nonzero signed average would give a false positive if taken alone. Each of the three measured rows obeys $D(+,+)+D(-,-)=D(+,-)=D(-,+)$. By linearity this identity holds for **every** fixed real choice of outlet weights. A nonzero gain $G$ would require $G+G=-G$. Even with a tolerance, the largest error on the four centered readings is at least $|G|$: the three errors in the first equality must account for $3G$. At the sign-preserving spacing every one of the four centered readings is zero.

## What this resolves for OW-01 and OW-12

On this instrument, target sign is visible during an independently reversible incident current. Steering proportional to the product of their signs fails as a description of the measured payout. The sign convention of the current is a witnessed difference between two physical contacts. Calling that current an electric field or interpreting an outlet count as momentum requires an independent calibration. The charge theorem for the OPH matter code still needs an identification of its electric generator on independently isolatable products. This experiment tests a proposed way to make that identification and establishes the alternatives which these receivers can distinguish.

[Collider replay](https://ldc.floatingpragma.ai/?view=openwave&experiment=retained-target-current-reversal) · [Registered comparison](PLAN.md) · [Dose books](books.json.gz) · [Current reversal books](reversals.json.gz) · [Independent reader](read.py) · [Native acquisition](acquire.py). Run `python3 -IBS read.py` here. In the candidate's native environment, `python -IB acquire.py` repeats both acquisitions at collar widths five and nine and checks the two archives.
