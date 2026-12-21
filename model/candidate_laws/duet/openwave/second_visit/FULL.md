# Counting the two tags with both five-level hands

The low number of informative pairs survives an independent calculation
of the expected count. Out of 524,288 qualifying launches the forecast
is 652.39. The four confirmation seeds give 599. Of those, 473 match.
Agreement conditional on the selected tags and the chance of qualifying
are separate tests.

[Calculation](full.py) · [All joint probabilities](full.json) ·
[Phase comparison](ECHO.md) · [Sampler](sample.py).
Run from the repository root with
`python -B -m model.candidate_laws.duet.openwave.second_visit.full`.
The calculation makes no new draws.

## What is checked independently

Use the sampler's actual address table, successive differences of its
cumulative probabilities, participant slots, remote readiness rates,
hand turns, work filters and analysers. Sum both visits directly on
all 625 entries of the two-hand density matrix. The calculation uses
neither the three-level truncation in the phase comparison nor a
hold count or clock recurrence. It retains both hands after every
ready or wait, including a refusal by the other participant.

For each proposal sum the response masks at 0 and 6 and the chance
that the other participants approve. Each mask acts diagonally on
the matrix entries before the turn. Let $A$ collect survival with no
turn, $H$ the approved hold filters, $T$ the hold operation, and
$M$ the accepted move filters. The matrix entering the move is

$$
M(I-A-TH)^{-1}X .
$$

A positive lower bound on joint move probability ensures termination.
Apply the turn and exchange to this matrix, summing over every work
label and retaining the new single's tag. On the refund the link is
scalar within each occupied sector. The next outward edge is blank.
Repeat from each of the three possible refund tags. The receipt
keeps **joint probabilities per qualifying launch**. First cause
0 is a refund, 15 and 16 are cancellations. Second cause −1 pools
all misses, 0 is a departure and 1 and 2 are donations. Each list
of tag pairs runs from final tag 0 through 4.

The checker also calls the sampler's move on 25 preparations spanning
the Hermitian test matrices, with deterministic inputs for all three
work branches. It compares the full phase probabilities and the rays
retained in a batch with alternating active and inactive entries.
This tests its local branch calculation. It does not validate the
random stream or prove that paths in a sample were grouped correctly.

## Where the confirmation counts differ

Each row requires all preceding stages. The last line requires both
the refund and departure tags to be 0 or 3. Only the single is read.

| Stage | Double count | Vacancy count | Prediction per launch, double | Prediction per launch, vacancy |
| --- | ---: | ---: | ---: | ---: |
| Refund | 52,033 | 51,979 | .20000000 | .20000000 |
| Refund tag 0 or 3 | 2,149 | 2,145 | .00850382 | .00850382 |
| New departure | 338 | 311 | .00131014 | .00131016 |
| Informative pair | 312 | 287 | .00124431 | .00124437 |

The two calculations agree on the last probability to within
$10^{-14}$. Both use the same proposal law and native detectors.
This rules out the reduction of the two hands as an explanation of
the shortfall at that scale. The count discrepancy remains open.
