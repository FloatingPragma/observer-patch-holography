# How long can the observers follow a moving load?

Observer 0 can follow the double that started at home 6 through
**27 moves across 11 homes**. Following its holders in turn gives
172 questions and 100 positive answers through the meeting that ends
the track. At that meeting, home 7 records tick 77 and home 4 records
tick 85. The double and a vacancy both become single loads.

This is a retrospective reading of one [Accord](../README.md) run at
L0, seed 1990003. The [calculation](tracks.py) checks the [receipt](tracks.json)
against the complete [journal delivered to observer 0](../observer0.json.gz).
The uncompressed SHA-256 is
`b74bdac6ae9808cfc94686e94642dad4705db60321303036b10e7acf06639a8c`.
Run `python -m model.candidate_laws.accord.openwave.tracks` from the
repository root.

## 2b · Match the two copies of each contact

Start at the first question of each of the ten doubles and ten
vacancies. Call their load minus one their sign. At a transfer, match
the seam and both local question numbers. Check that the two journal
entries agree. Continue with the receiving home's **next** question.
On a wait or a hold continue at the same home. Count the question
that ends a track. Count a tick only for a positive answer at the
current holder. These counts join local intervals without synchronizing
the clocks. Neither a sweep nor a delivery version measures duration.

For example, the vacancy from 4 moves 15 times. It meets the double
from 6 on seam `[56, 94]` at local questions `[170, 169]`. The same
seam already recorded a different cancellation at questions `[12, 10]`.
The version pair distinguishes them.

## 2a · Predict the next mark

There are 595 endpoint answers with an incoming double or vacancy.
Each belongs to exactly one track under [the exchange rule](../runner.py).
Use the supplied opening spin and cost, then the previously reported
axes and marks, to predict the next mark given its axis. For a recorded
answer y the [local reader](../axes.py) assigns probability
\(p=\mathrm{Tr}(K_y\rho K_y^\dagger)\) and uses the conditional
memory for the next question. Each comparison below sums natural
logarithms of the probability ratio for the same recorded answers.
Positive values favor memory transferred with a change of load.

| Answers scored | Against memory kept at home | Against reset before each question | Against also exchanging on accepted like pairs |
|---|---:|---:|---:|
| All 595, including waits | +8.083 | +3.297 | +9.571 |
| First answer after each of 59 moves | +1.362 | +1.324 | +0.708 |
| Double from 6, 172 answers | +4.458 | +3.026 | |
| Vacancy from 4, 169 answers | +0.323 | −0.336 | |

The fixed reader uses each home's entire earlier sequence, including
its questions at load one. The reset reader carries the opening
preparation and discards all subsequent changes before every question.
The third reader swaps the two memories at every accepted encounter
of like signs, even though the loads stay the same. This changes 13
of the 20 paths. Compare those readers on the common endpoint sets
in the first two rows. An individual origin can then denote a different
sequence of answers, so the last two cells are left blank.

The first-answer comparison includes every arrival, whatever the next
answer. The rows overlap. The double from 6 was selected afterwards
for making the most moves. These scores describe one stopped history.
They give neither an independent replication nor a unique identity
for every sign.

## 1 · What survives the repair

**OW-04.** Of 122 accepted encounters of a sign and a single, 59
move the sign and 63 leave it in place. Ten opening signs make no
move before cancellation. The records support transient transport
and test the memory carried along it. No load deviation survives
settlement. Establishing stability would require an independently
recognizable excitation through continued free evolution on a
specified window with a loss control. The conserved spin labels
remain readable even on singles.

**OW-08.** All 15 accepted like pairs retain their loads. The ten
accepted opposite pairs each leave two singles. This follows directly
from balancing the two loads. The memories still exist after this
step. There is no measured release of work to a separate radiation
receiver and no electric identification of the two signs. Exchanging
the names of vacancy and double preserves the cancellation records
up to that relabelling.
