# A free move distinguishes two orders of closed travel

22 December 2026 · Duet L0 · 1 and 2a

The prices of all twenty homes, their loads, every signed seam,
every final face report, the travel counts and all local tick
totals can agree. **The next free move from 1 to 5 still has
different probabilities.** The difference can even reverse when
the same three extra failed face questions precede both releases.

[Native calculation](order.py). Run from the repository root.

~~~sh
.venv/bin/python -B -m model.candidate_laws.duet.openwave.calorimeter.order
~~~

## 1 · Preparing the comparison

Start with Duet's ordinary opening hands, prices 19, a double at
1 and a vacancy at 10. Guide four moves of the double. Retain
first-offer approval on each. Use A, 1–0–1–2–1, or B, 1–2–1–0–1.

Each excursion costs each partner one reserve half on departure
and restores it on return. Each signed seam returns to zero.
Home 1 has four ready marks and 0 and 2 have two each. Match
the work and phase outcomes by directed leg across arms. Their
full conditional joint distributions agree. The order of the
receipts at 1 remains visible.

Try three releases.

* Release immediately. The zero final face contrasts follow from
  the recorded contacts.
* Collect actual quiet approvals at faces 0, 11, 10, 7, 6, 8, 9,
  3, 2, 4, 5, 1. Require approval on the first offer at each.
  Consecutive faces overlap and the last includes both 1 and 5.
  Every home adds three ticks.
* Before the approval at face 0 require three refusals at 0 while
  1, 2, 3 and 4 answer ready. Each of these four adds three
  further ticks. Prices and seam readings stay fixed.

The selection probabilities in A and B are respectively .0001935
and .0001961 for immediate release, about $1.5\,10^{-32}$ after
the survey and $1.2\,10^{-38}$ with the extra refusals. These
are finite conditional predictions. Direct frequency measurements
on the survey selections would be impractical.

## 2a · A fresh load contact

After release let Duet propose every question freely. Score one
if the first question touching either 1 or 5 is the moving
1→5 offer and it transfers the double. Score zero otherwise.
Each checks its first question on its own tape. Home 5 uses its
first ever question in the immediate arm. Five edges and four
faces touch the two homes. One of the two load settings on their
edge moves the double. Its probability among these questions is
$(.65/60)/(5(.75/30)+4(.25/12))=13/250$. Multiply by both
admission probabilities. Other offers before this first question
cannot change either admission or the shared edge.

| Release | A | B | B minus A per million | After erasing score coherences |
| --- | ---: | ---: | ---: | ---: |
| Immediate | .006082187 | .006094677 | +12.491 | +16.933 |
| Quiet survey | .006201216 | .006205762 | +4.545 | +7.399 |
| Survey with three refusals | .006245371 | .006244655 | −.717 | +.820 |

The final column gives the same difference per million after
removing off-diagonal terms between distinct work scores after
each guided move. This changes the sign in the last comparison.
Starting 1 in the upper hand $e_4$ instead erases the difference
on all three releases. Every port preserves that doublet and its
admission is scalar. An ordered classical memory is still possible.

## How the label match is checked

On an odd transfer the two outputs factor. The work and phase
detectors read only the outgoing single. At the next return the
tag at 1 affects the chance of approval, so it must be included.
The calculation composes all $15\times15$ pairs of work and phase
outcomes per excursion. In every weighted branch the returned
carrier gives the same normalized readings. Each excursion meets
a fresh partner. The two label distributions therefore multiply
once each is normalized, even with the final survey likelihood
for the last single at each partner included. The verifier compares
these distributions leg by leg to $10^{-12}$.

Independently, propagate the travelling hand by its ready filter
then the port pulse at $-\pi/6$ on each leg. Each return's common
block phase commutes with this admission test. For final score
weights $w_i$ and ready chances $r_i=\exp[(g_i-19)/16]$,
$k$ further ready marks at 1 give next admission
$\sum_i w_i r_i^{k+1}/\sum_i w_i r_i^k$. At $k=3$ the B minus A
difference is +.00025486. At $k=6$ it is −.00004019. A separate
native comparison checks both participants. The static work
reading survives these controls. Predicting subsequent motion
also requires information about the preceding comparisons.

## Removing the admission difference

[The hidden-order experiment](ARRIVAL.md) uses two different visit
counts and an upper hand whose readiness is independent of direction.
There the order changes the final tag while leaving the entire earlier
free record equal in distribution.
