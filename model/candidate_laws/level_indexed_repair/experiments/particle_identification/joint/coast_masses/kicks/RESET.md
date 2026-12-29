# What a second station reads during the recoil inquiry

**Observer 2038 can recover how many payments target 2044 needed for each reply.** Its book has no dose entries before the inquiry. Caller 2035 sends a payment to 2038 on the same local credit as each question to 2044. These are separate, bilaterally matched contacts. On its own receipt credits one and two, 2038 pays all three of its doors once per pilot turn. Compare its number of turns with the number of issues in 2044’s independent book, from each question up to and including the reply. [Native preparation](NATIVE.md) · [Bilateral books](books.json.gz)

| Target preparation | Pilot turns on credits 1, 2 | Target payouts through replies 1, 2 | Caller’s question and answer spans |
| --- | --- | --- | --- |
| Spending, doses 0, 3, 6 | 1, 3 | 1, 3 | 2, 4 |
| Spending, doses 1, 4, 7 | 3, 3 | 3, 3 | 4, 4 |
| Spending, doses 2, 5 | 2, 3 | 2, 3 | 3, 4 |
| Storing, all eight doses | 1, 3 | 1, 3 | 2, 4 |

Advancing only the initial door in a zero-dose control reproduces the second or third row. With the calibrated door sequence, the first turn count at 2038 also identifies 2044’s first payout destination. The counts 1, 2 and 3 select 2035, 2047 and 2021 respectively. The first turn count is available at 2038’s second receipt. Its ensuing three turns and the far-end payout sequence 2021, 2047, 2035 can then be predicted.

In every inquiry, subtracting the confirmed contributions from 2038 leaves exactly **one other caller credit in each span**, both funded by replies from 2044. This accounts for the entire raw echo-ratio variation in registered events. It uses the mounted schedule, which supplies one pilot turn per target payout. The subtraction counts events. The instrument at 2038 has no contact with 2044 and receives no independently dated report of its two turnarounds. The archive therefore measures their payout counts and local receipt credits, while their elapsed proper durations remain open.

## How much dose information survives a common reset?

Start every reader at the inquiry grant, retaining every subsequent paid word, including local order, contact and marks. All ten station books together give exactly **three distinct panels in 18 exposures**, occurring 11, 4 and 3 times. In particular, the whole panel agrees at doses 1, 4 and 7 on the *same initial door*, and at dose zero on the one-door-advanced control. Before the reset the caller received 0, 1, 2 or 3 preparation payments at these four settings. The pilot received none. The local initialization of the readers is an analysis on the same receipts; it makes no change to the native service or its ready doors.

Consequently any fixed reader using only these inquiry panels gives one value on the four settings. If a quantity claimed to be $a+bj$ at dose $j$ is recovered to within $\epsilon$ on each, then $6|b|\le 2\epsilon$ using doses 1 and 7. If the zero-dose opening-door control must also have the same physical intercept, $7|b|\le 2\epsilon$. These inequalities allow arbitrary deterministic re-dating from the ten fresh books, without a limit on clock precision. An independent oscillator, a retained preparation record or a further measurement supplies additional data. One calibration target would be to timestamp the same four question and reply events with an independent instrument while controlling turnaround. [Earlier subcredit resolution and memory bound](https://github.com/FloatingPragma/observer-patch-holography/blob/fd139b85f5/model/candidate_laws/level_indexed_repair/experiments/transverse_survey/reciprocal_beams/return_clocks/TIMING.md#what-would-the-caller-need-to-imitate-recoil)

Run `python3 -IBS reset.py` to verify each pilot turn, every target payout through both replies, the corresponding caller records and the three complete panels. [Independent reader](reset.py)
