# A two-stock orbital tag persists across a regional cut

Two simulated stations read a signed orbital correlation carried by a marked stock and a clear companion on the enrolled level-202 X cell. Ordinary posted delivery keeps both stocks and the tag at the source. Retaining both booked comparisons gives a completed nominal transfer on **one quarter** of all starts. On **one half** of starts only one stock crosses. The original tag then survives in a joint read across the cut and neither regional reader registers it alone. [Design](DESIGN.md) · [Booking, flux and tag counts](records.json)

## Observer records

The formation capture enrolls the single marked donor at archive row 6,396,870, port 8, and independently fixes the clear host rays. Compare region A's ports 8 and 9 with region B's ports 1 and 5. The two boundary bookings use the actual seams 8–1 and 9–5. The marked meter recognizes the entire marked sector, whereas the clear meter distinguishes a prepared two-line aperture from the orthogonal waiting stock. Both are separate from the joined orbital-parity read. The apparatus supplies coherent preparation of the mark with its clear companion and analyzers that use the announced turn to read in the transported basis. [Archive checks and original material](../../row_11/large_slice/lepton_search/SHARED_SPECTATORS.md)

The two launches are `(00 ± 11)/sqrt(2)` in the calibrated two-line bases. They have identical one-port detector laws. Each station samples 524,288 starts per setting, including every sign and no-move outcome. The three captured words use sweeps 1, 2 and 1,000. The fresh ordinary check independently draws both eight-shot count words from the fair sign law of the two orthogonal comparisons. Its two-port tag and flux agree with the fixed-word result under every one of the 81 possible count pairs. The read tests the candidate's ordinary product delivery on these prepared paired inputs.

| Comparison | Mark reaches destination | Both stocks reach destination | Parity on a completed arrival |
| --- | ---: | ---: | --- |
| Ordinary posted | 0 | 0 | No arrival |
| Retained matched phase | 1/2 | 1/4 | +1 |
| Retained crossed phase | 1/2 | 1/4 | −1 |
| Retained, phase erased | 1/2 | 1/4 | Equal +1 and −1 |
| Retained, reversed launch | 1/2 in reverse | 1/4 in reverse | +1 |
| Clear companion contact parked | 1/2 | 0 | No arrival |
| Clear source blank | 0 | 0 | No arrival |

The rates are the finite detector laws, checked against the independent count banks with simultaneous 99% allowances. Each retained sign puts the stayed and swapped amplitudes at magnitude one half before normalization. The independent destination stock filters separate these orthogonal address alternatives. The orbital tag in each selected path has the original relative sign up to its common path amplitude. The negative branch turns change the analyzer basis and are carried into both terminal projections. Reversing the launch reverses both oriented crossing records. Copying the launched orbital line into an unread record preserves all crossing probabilities and removes the signed parity distinction. Parking the companion contact leaves the marked current at one half and erases every receiver-pair arrival. The blank calibrates the marked-sector filter even when a clear tagged stock crosses.

## What continuity implies on these preparations

For either signed preparation, define $Q_A$ and $Q_B$ by the parity read when both stocks occupy that region, and $Q_\partial$ by the same read when the two stocks straddle the cut. Exactly one reading carries the original sign on every retained path. Thus the three readings sum to the launch sign. On split events $Q_A$ has fallen and $Q_B$ has zero gain. Any continuity equation using only the two regional readings would require those changes to be equal for a common signed flux. Their difference is precisely the straddling parity. Its stationarity is a statement on the measured preparation and the joined reader, with the original mark independently agreeing with the stock crossing. [Finite boundary-balance identity](BondBoundary.lean) · [Finite hopping-current support condition](../../../../../../Lean/Screen/SeamChargeContinuity.lean)

A decay-current test requires a same-source daughter and neutral emission, with compensation accounted for on every ordinary path. This replay calibrates a joint comparison that can distinguish transfer of a tagged orbital bond from transfer of only its charged member. The ordinary service gives zero across-cut transfer of either stock.

From RER:

```sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B -W error \
  -m model.candidate_laws.mamenas_visser.openwave.row_24.committed_bond_current
(cd Lean && lake env lean -j1 -DwarningAsError=true \
  ../model/candidate_laws/mamenas_visser/openwave/row_24/committed_bond_current/BondBoundary.lean)
```
