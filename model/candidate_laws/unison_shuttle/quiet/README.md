# Can a receiver identify an unforced cancellation?

**The first comparison has a simple alternative explanation.**
All twelve first cancellations took the shorter arc. A receiver
can therefore guess all twelve by counting edges. The [harder
comparison](AMBIGUOUS.md) includes all later cancellations
where either arc fits the actual meeting order. It includes
seven longer routes on the twelve new starts. The meter
comparison identifies all seven.

[Plan](PLAN.md) · [Complete settlements](sample/manifest.json)
· [Seals](sample/receipts.json) · [Selection and scores](result.json)
· [One write ahead](forward.json) · [Independent checks](test_quiet.py)

## 1 · No intervention

The [runner](run.py) samples twelve new random L2 starts and
lets Shuttle operate through delivery. Each of homes 0 and
319 can read the entire active record at its own seal. The
clock is the local active write with reference modular
increment $\pi/(6\log 3)$. All twelve first eligible rings
occur on write two, and all have twenty following writes.
The [reader](read.py) masks the interior transfers on that
write and proposes both arcs. It does not use the concealed
winners or the appointment order to choose the answer.

## 2a · What the meters predict

Use the [nonlinear conditional forecast](../relay/README.md)
from the first experiment. Scores below are signed toward the
recorded answer, in conditional standard errors from the
decision boundary. The expected score is half the predicted
separation. The last column tests the residual of the recorded
route against the absolute Gaussian instrument calibration.

| Start | Corner | Recorded | Next write | Twenty writes | Expected | Residual probability |
|---|---:|---|---:|---:|---:|---:|
| 240191 | 29 | B | 1.34 | 10.66 | 11.39 | 0.700 |
| 241191 | 35 | A | 0.001 | 8.63 | 8.32 | 0.269 |
| 242191 | 16 | A | 3.04 | 9.32 | 10.57 | 0.126 |
| 243191 | 8 | A | 3.04 | 7.34 | 5.52 | 0.680 |
| 244191 | 4 | A | 2.15 | 3.62 | 5.22 | 0.275 |
| 245191 | 25 | B | 0.56 | 9.00 | 7.16 | 0.491 |
| 246191 | 35 | A | 0.63 | 7.27 | 6.37 | 0.808 |
| 247191 | 104 | A | 0.52 | 9.65 | 8.70 | 0.930 |
| 248191 | 40 | B | 1.31 | 7.29 | 7.51 | 0.729 |
| 249191 | 27 | A | 1.85 | 8.20 | 7.88 | 0.696 |
| 250191 | 92 | B | 0.36 | 5.51 | 7.25 | 0.018 |
| 251191 | 20 | B | 2.41 | 5.30 | 7.08 | 0.423 |

Eleven full readings clear five errors. Nine do so with all
meters touching the source homes removed. The central loop
alone never does. None of the residual probabilities falls
below the planned $0.01/12$. Moving every initial contrast
one floating spacing preserves all choices. The twenty-write
reading uses subsequent transfers to predict separate meter
readings.

The **next write** uses no subsequent transfer. No individual
score clears five. The [external sum](forward.py) weights each
signed score by its predicted separation and divides by the
Euclidean norm of those separations. This exploratory summary
gives 4.88 with expected value 3.46 and unit noise. It uses the
actual route labels for scoring. No individual receiver pools
the twelve openings.

## 2b · Which readings are informative?

The [independent check](test_quiet.py) verifies the next-write
forecast without any later current. It also puts the two
candidate transfers back into the recorded appointments.
Only 245191 admits both with the order fixed. With the order
withheld, eleven of twelve admit the longer path for some
closing errors. On 247191 even the tie order between singles
prevents it. The full records can settle these questions
directly. Masking a comparison tests how much other records
retain about it.

The [follow-up](AMBIGUOUS.md) keeps both routes legal under
the recorded order. L2-247191 on write 53 at corner 149 and
L2-250191 on write 7 at corner 129 each admit two three-edge
paths with the very same boundary winners. The recorded path
wins by 10.58 and 9.43 detector errors respectively. The
readings distinguish circulation even when the final loads
and path lengths coincide. They establish no distance along
an independent radial dimension.
