# Can a second-ring observer tell where a pair was released?

**Yes, on a preparation with six empty catchers.** When observer 32670723 can buy its next job one grant cheaper, both releases came from 32670721. The observers at the other five exits have the corresponding implication for their own sources. Across all 15 distinct-source pairs and all 729 initial door settings, the outer observers recorded zero such payments. With two releases at the same source they recorded one in 41 of the 729 settings for each source. A quiet outer observer leaves the source ambiguous. [Bilateral records](books.json.gz) · [Exact reader](read.py)

## 2a · The measurement

Six occupied homes form a ring on a bounded Level 202 patch. Each has its own empty neighbouring catcher outside the ring. That catcher's first outgoing door leads to a second empty catcher further out. Add two units at once to any two ring homes, including twice at the same home, then allow ordinary repair to clear. The six initial ring doors range independently over their three possible settings. We give each of the 729 listed settings equal weight in reporting counts. The preparation supplies that enumeration and the receiving apparatus.

A catcher attempts its ready job on a copy after clearance. Whenever it cannot pay, give it one grant and try again. The successful payment appears in both partners' notebooks. An empty catcher needs two grants. A catcher with a deposit needs one. For example, further catcher 32670723 needed one on opening 438 and two on opening 365 after the same two grants to 32670721. Opening numbers index the preparation list. Its local time ordering is the arrival followed by its funding attempts and first successful payment. There is no conversion of graph contacts or scheduler steps to physical time or distance. [Native acquisition](acquire.py)

The six single-source launches on each opening measured the first catcher reached and the doors left by actual payments. To predict a pair, read one single release, then look up the other release on those new doors. Two exits at the same near catcher predict one job saving at that catcher and one at its further neighbour. Two different exits predict a saving at each near catcher. This predicted **all 15,309 simultaneous two-grant panels** in both source orders. The reader pairs each payment with the recipient's next matching entry and verifies local solvency. Separate copies priced 18 receiver jobs each on 60 pair trials and on the blank. The archive reproduces on collars four and six.

| Sources on the ring | Outer payments per 729 paired launches | Same initial doors restored between single launches¹ |
| --- | ---: | ---: |
| Same home | 41 | 729 |
| One contact apart | 0 | 370 |
| Two apart | 0 | 184 |
| Three apart | 0 | 130 |

¹The last column counts matching exits of two separately restored single-source runs. These counts are a different forecast for the same question. Drawing the two sets of doors independently also predicts coincidences in all four cases. Both comparisons use the recorded singles. Giving each near catcher a resident beforehand sends **all 60 tested single releases** to a further catcher. An outer payment identifies a common source only with the stated empty-catcher calibration.

## Why distinct sources cannot produce this reading

Consider any cycle of occupied homes, each with two cycle neighbours and its own empty exit. Put at most one grant at each home. As an upper bound, imagine three issues from each cycle home and none elsewhere. Each cycle home pays each of its three neighbours once and receives twice. Its final balance would equal its own grant, zero or one. Each exit would receive once and finish at one.

A legal run cannot exceed these counts. At the first attempted excess issue at a home, that home's own outgoing payments have reached the bound. Every other home's outgoing payments form a prefix of its comparison sequence, so the incoming payments at this home are at most the comparison total. Its balance is therefore at most one. An issue requires at least two. This argument uses upper bounds on sequences and does not require the comparison sequence itself to be executable. Thus any cleared release from distinct sites leaves exactly as many different near catchers able to buy the discounted job as there were sources. A held test on all 42 subsets of size three through six at ten openings confirmed all 420 predictions. [Held records](held_books.json.gz)

With two grants at a single home, allow it a fourth issue. That issue uses its first door again. If the door points to a cycle neighbour, that neighbour finishes at one in the comparison and the exits still issue nothing. If it points outward, allow that particular near catcher one issue to its empty further neighbour. All balances are again at most one. The same bound proves that only this source's further catcher can record the extra work. On the measured six-home cycle, this identifies the source in 246 of 4,374 co-located trials. The exact implication is independent of how often those preparations occur naturally.

[The Lean proof](LeastAction.lean) establishes the issue-count bound for any finite payer list and monotone prefixes of its door sequences. The reader checks the arithmetic premise on the mounted charts for every opening and each repeated source, and with all six distinct sources present. Removing grants preserves the upper bound. Run `lean +leanprover/lean4:v4.29.1 LeastAction.lean` to check the proof.

## Scope for microscopic measurements

This gives a one-sided detector of common origin for two unmarked grants, with a directly measured cost for a successful reading. A shared guide and finite-capacity catchers already account for the entire coincidence pattern. An exchange phase (OW-07) requires a phase-sensitive comparison. Binding (OW-16, OW-31) requires work to separate and restore an independently identified pair on the same preparation. The two-grant budget in this experiment is exactly recovered across the two layers. [Separate binding-work control](../../../../pair_capture_work/README.md)

Run `python3 -IBS read.py` for the observer-only audit, `python3 -IBS cards.py --check` for the replay, and `python3 -IB acquire.py` with the native dependencies to reacquire both archives.
