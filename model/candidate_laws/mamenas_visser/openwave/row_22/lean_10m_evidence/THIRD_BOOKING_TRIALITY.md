# A third seam booking and conserved colour

Three complete sign banks let a decoder reproduce the face reads of a persistent oriented seam on the 10M archive. A decoder enrolled on the first 500 sweeps has **zero held face appointments with both histories enrolled**. Replacing any one bank by its minus count forces all 60 conserved mixed-face classes to zero on the full record. These results measure the support available to a shared history decoder on the archived central patch. [Replay](third_booking_triality.py) · [Receipt](third-booking-triality.json)

## Book the same comparison across 60 mixed faces

Use the centre and its three archived neighbours, with the same clear-to-marked orientation at every unlike seam and zero on like seams. Reproduce **480,000 comparison bits** on unlike seams and **96,000 terminal bits** with the archived replay. At each dated mixed face compare the two unlike seams in the face's orientation. Offer three consecutive eight-shot sign banks at the same seam. On separate reads replace the oldest, middle or latest bank with its population count. The decoder is shared across all four owners and all dates in its window. [Earlier two-bank test](HISTORY_TRIALITY.md) · [Archive verification](../archive_colour_families/README.md)

Suppose the two read values differ by the fixed class of the dated face, with arithmetic modulo three. For each group of dated comparisons in which every history occurs with equal signed weight on both sides, the Lean implication gives a zero weighted sum of the face classes. The replay builds these cycle equations and verifies the signed history balance and rank certificates. Sixty independent equations force every class to zero. [Finite circulation implication](HistoryCirculation.lean) · [Representations and centre characters](../../../../../../Lean/Screen/Z6Descent.lean)

| Histories available to the shared decoder | Rank, sweeps 1–500 | Rank, sweeps 501–1,000 | Rank, all 1,000 sweeps |
| --- | ---: | ---: | ---: |
| Two latest banks and whether the oldest has at least four negatives | 60 | 60 | 60 |
| Two latest banks and oldest count | 7 | 9 | 60 |
| Oldest and latest banks with middle count | 7 | 10 | 60 |
| Two earliest banks and latest count | 8 | 7 | 60 |
| Three complete banks | 7 | 7 | 7 |

The joint window contains 59,880 face comparisons. Each half includes only triples fully within its own 500 sweeps and has 29,880 comparisons. All ranks are exact on these records. The inference assumes a time-independent read for each face and a shared seam decoder with the stated inputs.

## Compare a retrospective read with the held dates

The three-complete-bank equations admit a common decoder giving −1 on face (0,7,10) and +1 on face (0,10,11) of archived row 7,940,505. The profile agrees exactly with a separate persistent +1 read on their common oriented seam. It satisfies the closed-boundary sum and all 59,880 comparisons when enrolled over the full run. The zero profile also satisfies the record.

Enrolling the same decoder construction only on sweeps 1–500 gives the same nonzero profile on 996 dated comparisons at those two faces. On the 29,880 held face comparisons, the two required histories are never both present in the enrolled history table. The held banks therefore supply no complete repeat of that calibrated read. This makes a class inferred from retrospectively filled histories ambiguous with an arbitrary common decoder of the tape. The comparison that could resolve the ambiguity is an independently enrolled oriented link or centre reference with repeatable reads on the same transported source.

From the research root:

```sh
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -W error -m model.candidate_laws.mamenas_visser.openwave.row_22.lean_10m_evidence.third_booking_triality
(cd Lean && lake env lean -j1 ../model/candidate_laws/mamenas_visser/openwave/row_22/lean_10m_evidence/HistoryCirculation.lean)
```
