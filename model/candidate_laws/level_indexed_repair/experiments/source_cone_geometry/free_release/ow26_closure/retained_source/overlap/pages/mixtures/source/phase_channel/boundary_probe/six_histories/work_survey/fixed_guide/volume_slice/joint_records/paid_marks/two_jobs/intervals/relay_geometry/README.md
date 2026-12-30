# A range survey at Z’s twentieth receipt

Can Z and its three neighbours distinguish the two writers’ joint information by measuring geometry after their report has reached Z? **All six work distances were identical across the four writer answers.** Z did hear a difference in the timing of a later exchange. On the wider collar, changing which writer reported first reversed the sign of that difference. The report apparatus can therefore produce a timing shift at fixed measured work geometry.

We repeated the two paid jobs at both collar widths. E means the donor worked before the two exposures, L means after. The original writer, pickup and relay journals recover both answers. Each survey begins immediately after the paired payment giving Z receipt 20. All 98 commissioned grants have arrived by this cut. From copies of the cut we let ordinary repair settle, first without a new purchase and then with either 24 or 96 grants to exactly one of the four landmarks. The plan selected Z and all three of its own adjacent doors before acquisition. The reader matches payments at both ends. [Survey design](PLAN.md) · [Source and controls](../../README.md)

## What the four neighbours measured

Each observer counts its own issues. Subtract its no-purchase count from its count when station i buys N grants. Call the resulting response at j the number Hᵢⱼ. The existing reciprocal work ruler gives the squared distance between i and j as (Hᵢᵢ + Hⱼⱼ − Hᵢⱼ − Hⱼᵢ)/(3N). Apply the straight-chord convention of the earlier work survey to the six distances. The table gives the total area of the four faces, enclosed volume and angles between Z’s three chords. The angles and areas are reconstructed from paid distances. Conversion to optical distance or physical proper area is open. [Work ruler](../../../../../../../README.md)

| Collar | Purchase | Work area | Work volume | Three angles at Z |
|---|---:|---:|---:|---|
| 3 | 24 | 1.3971874 | 0.0824967 | 75.36°, 79.19°, 75.68° |
| 3 | 96 | 1.4046533 | 0.0835727 | 74.82°, 76.99°, 75.09° |
| 5 | 24 | 1.4042251 | 0.0831402 | 75.19°, 79.42°, 75.19° |
| 5 | 96 | 1.4268678 | 0.0854894 | 75.18°, 77.57°, 74.75° |

The reader verifies exact equality of six integer numerators across **all four answers, four job controls and both dispatch orders**, separately for each collar and dose. Moving the same survey back to receipt 17 changes at least one numerator at every dose and width. The first outward-and-return payments at Z’s three doors take 3, 2 and 1 of its own receipt increments in every post-report preparation. These increments include any wait at the responding receiver.

There is a reason for the equality of the completed work counts. On this fixed rotor network an issuing station dispatches its next ticket down its next door. Given any complete stable firing count, suppose another legal schedule first exceeds that count at one station. Up to that point the station has sent just as many tickets as in the complete schedule, and its neighbours have issued at most their complete counts. It has therefore received at most its complete receipts, leaving at most its stable stock. An additional legal issue there is impossible. Comparing two complete schedules in both directions proves equality. Earlier admissions may be moved to the start for this comparison because extra grants preserve legality of every already legal prefix. All preparations have the same mechanical starting configuration at receipt 17 and receive the same purchases. The reporter’s legal prefix can change which tickets have been issued by receipt 20. Subtracting the unfunded continuation from the funded one cancels that prefix. The proof applies to completed counts and leaves room for different local ticket sequences.

## What changed on one door

On Z’s first physical door, match the first outward payment to the neighbour’s first direct payment back after receiving it. Repeat using the first outgoing payment after Z receives that reply. The sixth such echo was selected retrospectively on the original runs. We fixed the ordinal, endpoint, clock and controls before acquiring the reversed dispatch. Entries below give the four durations for EE in answer order 00, 01, 10, 11. Both purchase sizes give every listed value. [Held intervention](REVERSAL.md)

| Collar | Dispatch | Sixth echo in Z receipts | Mixed difference (00 − 01 − 10 + 11) |
|---|---|---|---:|
| 3 | Original | 2, 3, 3, 3 | −1 |
| 3 | Reversed | 2, 3, 3, 3 | −1 |
| 5 | Original | 3, 4, 1, 1 | −1 |
| 5 | Reversed | 3, 4, 1, 4 | +2 |

The mixed difference vanishes in every EL, LE and LL control. For the joint probabilities p₀₀ = p₁₁ = t/2 and p₀₁ = p₁₀ = (1−t)/2, each writer’s individual probabilities stay fixed. The mean completed report costs also stay fixed: 53 issues at collar 3 and 47 at collar 5 for EE in either order. In every mode the exact individual cost is a collar-specific constant plus 15 times the left bit and 21 times the right bit. Physical stress and proper volume would need independent calibration.

The EE record entropy is ln(2) − t ln(t) − (1−t) ln(1−t). At t = 1/4 its slope is ln(3) in both dispatch orders. At collar 5 the mean sixth-echo slope goes from −1/2 to +1 receipt. No common scalar calibration of that echo can cancel the same nonzero entropy slope in both orders. In fact at least one absolute residual is at least ln(3), since two-thirds of the first plus one-third of the second residual before taking absolute values is exactly ln(3). This tests this receiver, clock, door and timing statistic. A physical entropy–area or mass–attraction implication would still need an independently calibrated boundary comparison or a theorem linking it to these records. [Independent entropy reading](../work_entropy.py)

## Replay

With assertions enabled, run `python3 -ISB read.py` from this directory. To regenerate both archives for comparison, use the project's NumPy-enabled Python to run `acquire.py` and then `acquire.py --reverse`. Each replay verifies the frozen archive after rebuilding the complete preparations. The two files contain 64 post-report cuts and nine ordinary continuations per cut, plus the receipt-17 survey controls.
