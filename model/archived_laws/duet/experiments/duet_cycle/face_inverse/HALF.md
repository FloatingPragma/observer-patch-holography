# How to halve the neutral survey

Five listeners on archived Duet Cycle, Level 0, can use **40,304,640
launches** over the three benchmark preparations. For each listener use
**65,536, 524,288, 458,752, 524,288, 589,824 and 524,288** launches at
stops **1, 2, 4, 6, 9 and 11**. This halves the [previous budget](README.md)
and costs 1/28.93 of the historical neutral survey (rounded).
The final law remains open.

[Plan](HALF_PLAN.md) · [Certificate](half.json) · [Replay](half_replay.json)

## 2a · Observer measurements

Each listener counts positive returns to its own home, including every
miss in the denominator. The graph, price rule and detector are supplied.
The inherited one-tail threshold is $1/57000$ for 285 fractions per
design. The two questions are whether any count table can retain the
target and another price vector together, and what the listeners
actually retain from the recorded streams.

| Exposures per listener in units of 65,536 | Launches | Exchanges | Benchmark targets with a possible rival |
|---|---:|---:|---:|
| Previous, 2 16 16 16 16 16 | 80,609,280 | 505,282,560 | 0 of 3 |
| Pilot reduction, 2 16 8 8 8 8 | 49,152,000 | 269,352,960 | 2 of 3 |
| Uniform half, 1 8 8 8 8 8 | 40,304,640 | 252,641,280 | 2 of 3 |
| Reallocated half, 1 8 7 8 9 8 | 40,304,640 | 257,556,480 | 0 of 3 |

The last row shifts one unit from stop 4 to stop 9. It buys separation
for 4,915,200 additional exchanges at the same launch count as uniform
halving. All schedules retain the continuous inverse and the same 90
neutral settings across preparations. The seven targets informed the
choice of allocation. Its optimality and separation on arbitrary
profiles remain open.

### Integer acceptance ranges

For $K$ binomial with parameters $N,p$, set $L(p)$ to the least integer
$k$ with $\Pr_p(K\le k)\ge 1/57000$. By complementing the count,
$U(p)=N-L(1-p)$. The exact two-sided Clopper–Pearson interval contains
$p$ precisely when $L(p)\le K\le U(p)$. The [verifier](half.py) uses
SciPy to propose each cut. Arb at 256 bits checks both sides of the
jump by regularized incomplete beta functions. It stops on an uncertain
comparison. Touching intervals share a valid count.

At half exposure the minimum exponent for stop 1 is 26.7075, above
10.95081. At stop 2 the 81 conditional comparisons all give disjoint
count ranges. The smallest difference between the higher lower cut
and the lower upper cut is 204 counts. The original prefix proof applies
when only the last four exposures are halved. In each case any rival
must match homes 0 through 9.

For each target the verifier enumerates the 59,048 distinct suffixes,
using the [affinity bound and error enclosure](README.md#numerical-safeguards)
to discard easy pairs. It checks the remaining pairs by integer ranges.
One disjoint channel suffices for exclusion. If every channel overlaps,
choosing an integer in each intersection gives an explicit common
table. The two schedules with eight units at each of the last four
stops share the same suffix analysis.

| Target | Equal late exposures, pairs needing cuts | Rivals retained on some table | Shifted exposures, pairs needing cuts | Rivals retained on some table |
|---|---:|---:|---:|---:|
| Opening 0 | 3 | 1 | 3 | 0 |
| Opening 1 | 6 | 1 | 6 | 0 |
| Opening 2 | 6 | 0 | 5 | 0 |
| Synthetic zero | 0 | 0 | 0 | 0 |
| Synthetic one | 10 | 10 | 10 | 0 |
| Synthetic two | 10 | 0 | 10 | 0 |
| Synthetic mixed | 3 | 0 | 3 | 0 |

All decisions resolved. The shifted schedule ensures uniqueness
**whenever the specified target survives**. The original simultaneous
coverage argument applies per fixed design under its sampling assumptions.

### Where stop 9 helps

For both openings 0 and 1, adding 1 at homes 10 and 14 and subtracting
1 at home 12 yields the sole rival under uniform halving. These rivals
have total price 18, while the openings have 17. The listeners cannot
use that private total to discard them. The examples concern the
declared alphabet. They establish neither a second realizable preparation
under the same protocol nor equal noiseless probabilities.

After the shift, home 1 at stop 9 alone distinguishes each pair.

| Opening | Target count range | Rival count range |
|---|---:|---:|
| 0 | 105,090–107,533 | 107,643–110,109 |
| 1 | 133,187–135,854 | 135,995–138,681 |

The [certificate](half.json) stores common tables for both equal
late schedules. Concatenate the ten entries in `prefix_counts` for the
schedule and a rival's twenty `shared_counts`, ordered by stop then home.
The [tests](test_half.py) submit one such table to the full reader and
check every example against the archived symmetric solver.

Possible ambiguity is rare in the independent sampling model. For the
twenty late channels alone, multiply the binomial masses of their
intersection ranges at the target. For openings 0 and 1 the products
are about $2.75\times10^{-21}$ and $4.51\times10^{-20}$. These upper-bound
joint retention of each indicated pair across all 30 channels if the late
series are independent. They do not bound the probability of losing
the true profile.

## 2b · Observer comparison

The [retrospective replay](half_replay.py) checks all 90 original stream
hashes and histograms, then takes the first requested bytes of each
stream. It gives the reader only the positive count array and public
settings. Every schedule recovered one profile per opening, all 60
prices and exactly the [original sealed forecasts](sealed.json).
No truth was excluded and no boundary remained uncertain. These results
reuse the same observations. The 195 historical confirmations supply
no additional independent validation of the allocation. There is no
joint coverage claim across the three overlapping replays.

## Reproduce

Use the pinned environment from the [primary replay](README.md#offline-replay).
The certificate and tests require no raw data. The optional last command
needs the original external directory containing the 90 neutral files.
All commands run from the repository root. Compare parsed JSON values.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
M=model.archived_laws.duet.experiments.duet_cycle.face_inverse
CHECK=$(mktemp -d)
python -B -m "$M.half" > "$CHECK/half.json"
python -B -m pytest -q -W error -o consider_namespace_packages=true model/archived_laws/duet/experiments/duet_cycle/face_inverse
python -B -m "$M.half_replay" "$OUT/run" > "$CHECK/half_replay.json"
```
