# Predicting a clock difference from four work ranges

On the complete Level 2 screen, observer 258 sends one work unit at a time. On one preparation home 276 holds every payment it receives. On another home 266 does so. Each stops at its own 512th captured ticket. On matched ordinary runs, the same number of grants reaches clearance with the shutter disabled. For each remote observer, count the receipts missing during capture compared with ordinary operation. Moving the capture from 266 to 276 changes that shortage differently at two receiving observers. Before reading either receiver, an earlier range survey bounds **the change at 268 minus the change at 78 between −434 and −99 receipts**. Their books give **−262**. The two storage homes reached their stops after 1,437 and 1,231 admissions respectively. No shared elapsed time enters this comparison.

| Whole screen and cut | Receiving pair with the clearest advance sign at 512 captures | Signed difference allowed by earlier purchases | Observed |
|---|---|---:|---:|
| Level 1, 512 | 141 and 11 | +150 to +394 | +277 |
| Level 2, 512 | 268 and 78 | −434 to −99 | −262 |

The reader evaluates **every** pair of the five enrolled receiving clocks. The original 384-grant ruler guarantees the sign for four of ten pairs on each screen at 512 captures. At 128 captures its advance bands contain zero for all pairs. The prediction becomes exact on all 40 comparisons when the calibrated door network and separate end-of-exposure direction surveys are used. Returning the escrow reproduces the shortfall on each of the six payment channels at every receiving observer. Grouping the grants into one ordinary release also returns the ordinary per-channel totals. The histories and the number of emitter admissions can differ. [Registered measurement](PLAN.md) · [Observer books](books.json.gz)

### Why four ranges predict a temporal reading

Call the two storage homes p and q, and the two clocks y and z. Let d be the calibrated work distance and W the common capture count. If S(p,y) is the number of y's missing receipts when p takes the work, the observed difference is S(p,y) − S(q,y) − S(p,z) + S(q,z). Its limiting coefficient per captured unit, before finite door corrections, is

    (3/2) × [d(p,z)² + d(q,y)² − d(p,y)² − d(q,z)²].

The earlier paid door survey gives a reciprocal response U(y,p). Its squared range d(p,y)² is [U(p,p)+U(y,y)−2U(y,p)]/3. In the four-range expression every self-reading cancels. Holding an amount W at p changes the outside clock y by W U(y,p) plus its final partial door turn. The exact four-range identity therefore predicts how the difference between two receiving clocks changes as the storage site moves. The coefficient 3/2 follows from the three-door work ruler. [Reciprocity and source correction](../../README.md) · [Checked algebra and error propagation](Ranges.lean)

The advance band uses the actual range purchases on the earlier fully occupied specimen. For a difference of two receivers, let B(y,z) be the sum over homes of the largest absolute corrected increment of their difference on any of the three doors. Three consecutive increments sum to zero. The two storage exposures together contribute at most 2B(y,z) receipts of error. At ruler dose m, the direct and reciprocal purchases contribute at most [B(y,z)+B(p,q)]/m to the coefficient. This covers all allowed starting and ending directions. Reading the final directions removes the finite correction without opening the remote clock books. [Independent reader](read.py)

Each source uses supplied storage and refunds. The temporal quantity predicted here is a change in receipts. Identifying a clock that measures gravitational redshift requires an independent elapsed-time calibration.

### Could ordinary inverse-distance potentials give these readings?

Subtracting the responses to the two locations cancels an additive offset specific to each receiving clock. Allow any common remaining offset and two independent nonnegative source strengths. On Level 2 at 128 captures, the five observers read differences of −112, −53, −65, −49 and −72 receipts. No inverse-distance fit covers them, even allowing each difference to vary independently by 0.03 receipt **per capture** and each of the ten work distances by 0.1%. The result holds for each of eight earlier 384-grant surveys and for the calibrated limiting ruler. At 512 captures the raw exclusion holds at 0.005 per capture. At 0.01 some fits return. On Level 1 at 128 captures a positive-strength fit on the blank ruler reproduces every normalized reading within 0.0092. These allowances are explicit tolerances on this test, in work and receipt units. A spatially varying boundary contribution or a different physical clock can give a different potential comparison. [Exact feasibility checks and positive controls](potential.py)

Run `python3 -IBS read.py` and `python3 -IBS potential.py`. The simulator replay is `python3 -IB acquire.py`. From the RER Lean project run `lake env lean /absolute/path/to/Ranges.lean`.
