# A clock with two distinguishable readings per pilot turn

Station W receives one payment from driver 8 and then one from F in each full turn. W can use these as two successive readings of **its own incoming record clock**. The pilot drivers supply the apparatus by paying through three exits in succession. The driver’s outgoing counter controls the shutter. The receiving observer’s notebook tells when the marker arrived.

We learned the alternating order from the first 76 turns of the vacant 222 ring. W then correctly predicted the sources of all 154 subsequent receipts in each of the 32 Level 202 preparations. To test the timing with a new signal, we reopened the original preparations with a one-bit shutter driven by the chosen emitter’s own outgoing count.

| New native preparation | Predicted W reading | Independent recipient | Result |
|---|---:|---|---|
| Open driver 8 after 228 local payments | 153 | Station 15, pilot receipt 77 | Both readings correct in 32/32 |
| Open F after 228 local payments | 154 | Y, pilot receipt 77 | Both readings correct in 32/32 |
| Open F after 231 local payments | 156 | Y, pilot receipt 78 | Both readings correct in 32/32 |
| Keep the source closed | No marker | No marker | All 32 quiet |

W resolves the order of two different marked deliveries inside one turn. Each marked transfer carries matching labels in its issuer’s and receiver’s books. Removing the marker restores every ordinary notebook byte. The same counting instrument worked on both source holdings, both guides, both funding patterns and all four free-flight preparations.

## Using the dial to measure duration

Here is one operational setting. Give each of the three successive payments of a regular pilot issuer one third of its full turn. Place F’s payment to W half a turn after driver 8’s payment to W. Assign each signed link a transit of 1/12 turn. Only one relative phase then remains to set. For each guide and source holding, take the midpoint of its allowed interval from the early 222 long calibration. It preserved every signed comparison in the held 77 turns on all eight funding and flight variants per guide and holding, 32/32 in total. The reader cuts the books at complete bilateral transfers before fitting, then verifies a strict dating of the held records. The two pilots and their buyers keep their own clocks throughout. A shared date is a description of their comparisons.

The **one-half setting is a convention**. Let λ be the fraction of each W turn between the receipt from 8 and the receipt from F. In the equal-third emission model with a common hop duration d, the complete books on each preparation allow **every** pair with 0 < λ < 1 and 0 < d < 1/6 of a pilot turn. We checked whole-book dates at the four weak corners and a strict interior setting. Linear interpolation then yields strict dates throughout this rectangle. The upper endpoint on d comes from two signed transits inside one emitter-payment interval. W’s reliably distinguishable marker positions 153 and 154 alone supply no duration in seconds.

**The counter travels between preparations. Its clock setting can change.** On the 222 bypass, let H be the date when F first paid Y minus the date when K first paid O. H is a relative phase inferred from shared tickets under the stated convention. The vacant late comparison gives H < −d. The occupied early comparison gives H > 1/3 + d, both in units of a full pilot turn. The implied increase exceeds one third of a turn plus the two hop durations. A single transferable phase fails even on the bypass. The same comparison on the ring still allows a common phase for that pair of time windows. A change of initial clock phase and a change in clock rate have different predictions.

Run `python3 -IBS read.py`, `python3 -IBS timing.py`, `python3 -IBS fine.py` and `python3 -IBS transfer.py` here. Four native replays use RER’s simulation Python with `python -IB acquire.py MODE`, where MODE is `X77`, `F77`, `F78` or `closed`. [Registered comparisons](PLAN.md) · [Earlier whole-period clock transfer](../../RATES.md)
