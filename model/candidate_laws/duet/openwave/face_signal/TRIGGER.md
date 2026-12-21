# Switching the arrival order at fixed source and cost

[Matched triggers](trigger.py) · [Records](trigger.json) ·
[Native lottery](native.py) · [All answers](native.json) ·
[Upper sector](draw.py) · [Counts](draw.json)

## 2a · A question the two listeners can settle

Give 6 and 15 one common question on face 4. From then on each counts
questions and local ready answers until its **own first face release**,
including that event. A listener sees a release even if a neighbour
gets paid. Keep counting releases through the event that changes their
shared edge. They can now compare both counts. No synchronisation of
independent clocks is used.

| Supplied route | Releases witnessed by 6 | By 15 | First to witness a release | Final edge 6–15 |
|---|---:|---:|---|---:|
| L | 1 | 2 | 15 | $-s$ |
| R | 2 | 1 | 6 | $-s$ |

This prediction holds almost surely. Even just asking whether **my
own reserve was credited by a face** distinguishes the routes. With one
opportunity the chance is $1/5$, with two it is $1-(4/5)^2=9/25$.
The drawn payee cannot affect approval. Conditional on any earlier
answers each new release therefore has a fresh uniform payee.
Reserve transfers are a different local record.

## 1 · How to prepare both runs

Use [Duet L0](../../SPEC.md). All seams start blank, all hands in upper
tag 4, all loads single except $1+s$ at 0 and $1-s$ at 10, $s=\pm1$.
Start with **identical** reserves. In half units above six put 6 at 0,
2 at 13 and one each at 3, 8, 10 and 14. Each directed arrow in the
second column pays one half. Each arrow in the third moves sign $s$.

| Arm | First distribute the halves | Then move the sign |
|---|---|---|
| L | 8→18→9, 3→2, 0→1, 13→18 | 0→1→2→9→18→13 |
| R | 3→4→7, 8→17, 0→4, 13→12 | 0→4→7→17→12→13 |

The marker on face 4 is the **first question of all five participants**
6, 10, 11, 15, 16. Its five edges are blank. Keep any answers. Move
the opposite sign from 10 to 14. Cancel at 13–14. The two final
comparisons involve neither listener. Home 10 links the marker to
the move and 14 links the move to the cancellation.

**Supplied preparation, free future.** Offer each specified transfer,
move and cancellation until approved. Retain every wait, work reading
and tag. The marker is asked just once. This procedure finishes almost
surely by the finite budget and positive admission floor. Release the
proposal lottery immediately after cancellation. Observers count no
preparatory retries on other people's clocks. A specified uninterrupted
prefix with work answer 3 and tag 4 at newly single homes would have
probability of order $10^{-31}$ under entirely free offers. The experiment
does not wait for that prefix to occur spontaneously.

## 2b · The order the records force

Neither preparation ever offers a face with a profitable release before
strict. In fact every possible face then has absolute contrast at most
two. The last move leaves all prices at their floor. Strict creates two
spare halves at 13 and 14 together and raises seam cost from 6 to 7.
Both signs disappear. The set of enabled faces now contains exactly
one member at every step until the following list ends.

| Arm | Faces in order | Witnesses shared with the preceding event, starting at strict |
|---|---|---|
| L | 8, 1, 9, 5 | 13–14, 9–19, 5–19, 5–15 |
| R | 3, 2, 11, 4 | 13–14, 11–12, 7–16, 6–16 |

The two entering seam lists differ by one closed ten-edge walk.
They agree on the divergence, on every edge incident to either listener,
on 13–14, on all prices and on the total squared cost. All loads stay
single. Every successful step removes exactly one unit from the cost,
independently of payee. Every other question preserves the seams.
Positive conditional success bounds give completion with probability one.
The two final seam lists coincide on **all 30 edges**. The listeners can
compare these claims through the delivered journals. The preparation
histories themselves disclose the route to anyone who reads them.

In the receipt the local entry 0 means the release did not touch
6–15. The last entry is the signed write on that edge. The difference
in participation already decides the order before any clock averages.
A clock comparison by itself can give the opposite order on one run.

## Why the mean tick gap must reverse

Write $d=\exp[-(3-\gamma)/16]$ and $b=165/(25d^5)$. In units of one
proposal in 1,200, either home is asked with weight 165 and the unique
enabled face with weight 25. Stage $j=1,\ldots,4$ starts with $j$ excess
units. An upper hand with excess $x$ has ready probability $d e^{-x/16}$.
An arbitrary hand loses at most an additional factor $e^{-\gamma/16}$.
Only homes on the two matter paths could have left the upper sector.
Equal-load turns preserve it and no further receiving single is created.

At most $u=(4,3,3,2)$ such homes participate on the four faces.
The release weight at any point in stage $j$ lies between
$25 d^5 e^{-(j+u_j\gamma)/16}$ and $25d^5$. Sum conditional event
probabilities over all proposals reached in this stage. The release
sum is one. The expected number of questions at either home therefore
lies in $[b,b e^{(j+u_j\gamma)/16}]$. Both expectations are **equal**
through the common stopping face, including that question. Counting to
the first personal release omits the fourth stage at the earlier listener.
Hence the mean question difference is positive on L and negative on R.

Ready counts require a correction. In the first three stages either
listener stays upper. The difference in their ready weights is at most
$165d(1-e^{-j/16})$. Thus the cumulative mean difference there has
magnitude at most $dbD$, where

$$
D=\sum_{j=1}^3(e^{j/16}-1)e^{u_j\gamma/16}<1.
$$

In the last stage the late listener belongs to the enabled face. The
same home readiness multiplies both its tick weight and the release
weight. It cancels in the ratio. The other four hands give a mean
contribution in $db[1,e^{(4+u_4\gamma)/16}]$. Subtracting the earlier
bound leaves a **strictly positive** gap $db(1-D)$ in favour of the
late listener. These sums allow arbitrary intervening payments and
waits. In the all-upper experiment set every $u_j$ to zero.

| Mean at 6 minus mean at 15 | Predicted magnitude | L observed | R observed |
|---|---:|---:|---:|
| All answers, questions | 7.436–13.246 | +8.477 ± .585 | −7.602 ± .577 |
| All answers, ticks | 2.334–17.861 | +8.348 ± .569 | −7.438 ± .572 |
| Upper, questions | 7.436–9.549 | +7.846 ± .035 | −8.064 ± .035 |
| Upper, ticks | 4.328–12.257 | +7.672 ± .034 | −7.844 ± .034 |

Uncertainties are one simulation standard error. The first two lines
use 256 full native trials per arm balanced over both signs and both
strict settings. L retained 445 preparatory waits and 117 trials with
other tags. R retained 477 and 113. The count of trials paying 6 at
least once was 54 versus 88. For 15 it was 95 versus 51.

The other lines use 65,536 upper-sector continuations per arm, $s=+1$,
strict setting 0. On L, 8,995 runs have fewer ticks at 6 than at 15
despite the order of their releases. On R, 8,890 runs have more. The
first four lotteries per arm were replayed using native comparisons.
A model seeing only the shared marker, final charges, price vector at
launch and scalar cost cannot give both mean delays. A model retaining
the trail can. This test supplies no physical separation of the homes.
