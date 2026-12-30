# A return standard in one continuous history

**Observer 12 receives two payments from 27. How much time lies between them?** The same observer first records a short return and later compares three intervals against it. They span **four, five and six returns** if the response to each local passage repeats. The comparison allows a separate date for every payment, even two which arrive together. The same four entries at 12 alone can span one, two, three or five returns.

This is a finite result on a paid instrument in level-indexed repair v0.1, bounded Level 202, seed 1477. We use register addresses on that patch. The final law remains open. The return standard includes handling and leaves proper time open.

## 2a · What 12 can read

Keep the quiet account of the [weighed source](SOURCE.md). The first purchase of 97 at 5 belongs to its earlier preparation. Buy 97 at 46 and let the bank clear. **At credits 166 and 167, 12 hears from 27.** These are payments four and five on that contact since the purchase. Between them 12 makes its second payment back to 27. Call the interval R. Buy 97 at 5 on the result. Keep the proceeds and both books. All three later trials run successively on the same account.

| First exit at 44 | Paid adjustments | Credits at 12 for consecutive payments from 27 | Jobs by 12 between them | Second payment from 27 relative to the return from 5 | Inferred span |
|---|---:|---|---:|---|---:|
| 27 | 19 | 457 and 458 | 1 | Earlier, one job between | 4R |
| 69 | 11 | 461 and 463 | 1 | Same intake, 5 first | 5R |
| 67 | 18 | 469 and 471 | 2 | Later, one job between | 6R |

The [advance plan](SERIAL_PLAN.md) specifies each starting exit. A turn costs one actual purchase with the delivery parked. The preparation keeps every working balance. The subsequent release admits one grant each at 12 and 46. No further adjustment takes place until settlement. Each trial retains the previous trial's payments, balances and door changes.

**A local ambiguity.** At credits 164–166, 167–169 and 239–241 during the purchase at 46, and 461–463 in the middle trial, 12 reads the following exact stretch.

    Receive from 27. Pay 5. Receive from 5. Receive from 27.

The calibrated intervals are **2R, 3R, R and 5R** respectively. All four start at credit two modulo three. Even the complete signed stretch and that starting phase fail to determine a duration. This comparison permits earlier memory and other observers to help. It excludes a clock based on those inputs alone within the passage model below.

## 2b · The timing hypothesis and the proof

Match each working payment by directed contact and ordinal in both local books. For an incoming payment by p at h in the ordered group S, and an immediate issue by h to k, write

    date(outgoing payment) − date(incoming payment) = D(p, h, S, k, b, j).

Here b is the number of issues in the burst and j the issue position, starting at zero. Require a positive value which repeats for that tuple. This extends the [individual payment clock](../../../collective_current/flight_clocks/contact_clocks/widths/wire/PROOF.md) by allowing the burst size and position to matter. It allows arbitrary dependence on the incoming payers. It excludes dependence on earlier history at fixed arguments, and on the other arrivals at the destination. It assumes no equality between the dates of two different issues or receipts.

During calibration skip the first receipt group at each station. An initial vacancy can take one grant silently. Thereafter a receipt leaves a payable surplus. The first three issues after the group, or all if fewer, occur at the first opportunity. At launch the tested stations already have residents. For every immediate issue include a passage from **each** receipt in its group. The resulting date equations do not assign a grant to an exit.

The [reader](payer_time.py) walks a tree in each connected component of the payment graph. Add a passage symbol going forward and subtract it going back. Two paths to the same payment must have the same sum. Every remaining edge supplies one such equation. The checker verifies zero total signed length around every circuit, so equal positive delays supply a consistency witness. It then eliminates the equations by exact integer operations. The timing claim follows when the target difference minus the proposed multiple of R reduces to zero. The choice of unit is observable. The two measured passages through the intervening payment from 12 to 27 sum to the same value as the two opposite single-payer rebounds on the bond between 5 and 12.

**How the branches enter.** Both 12 and 46 pay 27, which replies to 12 and pays 44. Subtract the passage from the incoming payment by 12 to the reply to 12. Add the passage from that same incoming payment to the issue to 44. The difference gives the separation of the two launch issues. Continue adding the recorded passages to the second payment from 27 to 12.

- From 27 through 44 and back to 27 takes two, four or six transfers. The longer choices include a visit to 69 or visits to both 67 and 69.
- All three continue from 27 through 46, 71, 46, 31, 46, 27 and 12.
- In parallel the first payment to 12 starts the ten-transfer loop through 5. The checker follows each immediate issue along both branches. It never uses the measured comparison at 12 to set a delay.

The 23 stations are the twelve on the earlier [matched routes](SOURCE.md) and their immediate neighbours. Each pulse supplies its own equations. Only the passage parameters carry over. No absolute origin or elapsed time between preparations enters.

| Continuous history used for calibration | Independent equations | Reference spans determined | Source comparison through 25 |
|---|---:|---|---|
| Two later pulses, 23 stations | 681 | 4R only | Open |
| Add the original opening at 5 | 740 | 4R, 5R, 6R | 5R after the offset correction below |
| Two later pulses plus stations 29, 42 and 50 | 873 | 4R, 5R, 6R | Open |

The three extra stations were selected retrospectively. The smaller panel's missing implications remain part of the result. The table concerns the stated linear equations. It makes no claim that every possible reader needs all these stations.

## 2b · Timing the source through a different payer

The [original single flight](SOURCE.md) arrives at 12 from 27 and returns from 5. These endpoints use different contacts. Shifting every payment date on just one directed contact by a small constant shifts this raw interval and preserves the form of every equation, since D may absorb the difference of the two endpoint shifts. No such change affects the interval between consecutive payments on one contact.

Use a separate intake at 12 containing payments from both 5 and 27 followed by an issue to 25. Subtract the delay from the payment by 27 to that issue from the delay from the payment by 5 to that same issue. Adding this difference to the raw source interval cancels the contact offsets. In the middle trial the two branches supply exactly this comparison through the first issue to 25. Both paths give 5R. This establishes the corrected interval, leaving the two raw arrival dates free to differ.

## Controls and scope

The [first experiment](PAYER_PLAN.md) used the same two calibration purchases on separate copies. Those two pulses alone fixed all three reference intervals. With the earlier opening included, twelve of the fifteen recorded choices of shared exit, payer group and issue position fixed the corrected source span at 5R. The three unresolved choices all have 5, 25 and 27 paying together and the issues starting toward 27, then 5, then 25.

On separate copies, funding 12 alone reproduced the original 32 source transfers after the first payment to 27. Joint launches retained prefixes of 13, 32 and 23 original transfers in local order. In all three, 207 received once from 162. Only the middle trial retained all 32. The longer continuous experiment tests the clock. Its extra traffic changes the later source history.

**What could change the reading?** In all three launches 27 first receives from 12 and 46 together, then from 44 alone, then from 46 alone. This stretch never occurs within any of the three calibration pulses. A special delay on the next payment to 12 after this stretch would escape those calibration tests. Further memory is a testable alternative. The ratios also leave the [division between transit and handling](../../../collective_current/flight_clocks/contact_clocks/widths/wire/FLIGHT.md) open. They establish neither an electron identity nor a rest energy.

Run `python -IBS payer_time.py` for the book checks. Reacquire with `python -IB` and each script below in the native environment. Both service enumerations agree. A second ordinary settlement at each launch checks the actual funded cut. This matters because the opening allocation assumes every delivery stays in circulation. The lab parks the turn payments and leaves journal space unused.

| Acquisition | Records | SHA-256 |
|---|---|---|
| [Independent pulses](payer_pulses.py) | [Books](payer_pulses.json.gz) | `86fe60855ffdbcb498d215d452834b154229216c5741fb265d5d10d22ae92ef0` |
| [Independent launches](payer_launch.py) | [Books](payer_launch.json.gz) | `1d686e1f92b3c31aa879782822089a32957fd53a4438d176b638a16927f6ca31` |
| [One continuous account](serial.py) | [Books](serial.json.gz) | `1af313026ec02a33eee126ed2b2ac880d62f861e03a93d87fb60eba37d3f715a` |
