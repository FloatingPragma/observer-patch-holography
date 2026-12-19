# What comes back to a sender on ordinary Thread?

**A sends a double or a vacancy to B. From their next contact A can
predict the signs of two meter comparisons that B made after receiving
it.** Across 12,353 eligible launches, A guessed both signs correctly
3,648 times and both incorrectly 2,385 times. On the remaining 6,320
the signs disagreed and the score was zero. An actual transfer back
versus a miss carries the same information when the offer favours
return. These are local predictions pooled over many homes.

[Plan](PLAN.md) · [Archive and packet hashes](view/hashes.json) ·
[Extraction](packet.py) · [Reader](read.py) · [Scores and examples](results.json) ·
[Independent checks](test_key.py)

## 1 · When is the same deviation available?

Retrospective comparison on three prior ordinary L3 settlements of
[Thread](../law.py). No new draw, intervention or programmed reply.
The extractor checks every full archive against its earlier manifest,
rebuilds the commitments and independently extracts both sealed
deliveries at 0 and 1279. All selected words and meters agree.

| Start and source | Active writes | Seals, 0 and 1279 | Isolated B closes | Eligible launches | Presented to A | Returned to A |
|---|---:|---:|---:|---:|---:|---:|
| [1503001](../phase/manifest.json) | 272 | 320, 316 | 1,611 | 1,403 | 948 | 479 |
| [1513001](../confirm_view/manifest.json) | 4,518 | 4,566, 4,562 | 9,602 | 8,374 | 5,439 | 2,675 |
| [1663001](../clock_past/fresh/view/manifest.json) | 443 | 491, 487 | 2,942 | 2,576 | 1,687 | 858 |

On active write $t$ a moving odd split transfers a deviation $q=+1$
or $-1$ from A to a single B. Both retain their resulting loads
through this close. B meets only singles afterwards on $t$. Require
another active write, decided by the closing loads. No selection uses
a fresh closing error, hand sign, future appointment or successful
return. A can make the guess locally. Certifying eligibility takes
the shared records at seal.

**No re-entry.** Strengthen the [first departure test](../first_move/README.md)
using only those loads and the original ballot. Mark each neighbour
of each nonsingle with a distinct bit. Propagate unions along all
initially single–single pairs in ballot order. Their priorities tie
at zero, preserving this relative order under every closing reading.
Keep B when all three neighbours start single and each retains only
its own bit.

Any deviation reaching a neighbour from elsewhere must have left
some initially nonsingle home for the last time. From that exit
to the neighbour it uses only initially single homes, along a
route included in the propagation. A deviation leaving B itself
cannot return via a different neighbour without carrying the first
neighbour's bit there. The same edge is served just once. Thus all
three partners arrive single and once B sends the deviation onward
it cannot reacquire it during the write. The reader checks every
partner, both copies of the A–B comparison, ranks and releases.
A reverse traversal checks the cones independently. Requiring
disjoint B corner sets and distinct control seams at each close
removed no further launches here.

## 2a · A hidden reading at B

On the two incident seams other than A, B forms the signs

$$
K_j=\operatorname{sign}\big[q(C_j-O_j-g_j-F_j)\big],\qquad
K=(K_1+K_2)/2 .
$$

Everything is in B's orientation on write $t$. $C$ is the closing
reading, $O$ the opening pair average, $g$ the signed gain and $F$
the [measured loop contribution](../local_signal/FIELD.md). The latter
sums $\pm(2/m)(2 I_3-3 I_2)/5$ for incident corners of length $m$,
positive on entry. The closing reading follows the transfer. Both
comparisons are available by B's close before its next contact with A.
Some incident loop readings are shared with A. The predictor uses
none of these meters or B's appointment order.

A reads its own launch word (68 for a double, 12 for a vacancy) and
the incoming load at its next contact with B. Guess **minus** for
both signs if B presents the deviation and **plus** otherwise.
The second test uses A's own fresh offer direction to identify when
A would take the deviation if offered. This fair comparison is
independent of B's competing rankings. Guess minus if A actually
takes it back and plus on every miss in that subset. No score
depends on how long the returning deviation stays.

* The first eligible send on 1663001 is home 801 to 812 on write 3.
  Home 801 reads 68. Home 812 receives on its last contact and
  records two negative signs. On 4 it visits 801 first and returns
  the double. Home 801 reads 52, predicting both correctly.
* The first on 1513001 is 567 to 565 on 2. Word 30 on 3 presents
  the vacancy and keeps it at 565. Both signs were positive, a miss.
* Home 0 has 20 eligible sends, all on 1513001. It reads 68 to
  64 on 430 and 50 on 431, correctly predicting two negatives.
  The presentation test there has 11 correct, 2 wrong, 7 split
  and log evidence 2.29. The return subset has 5, 1 and 6 with
  log evidence 0.81. Neither resolves the comparison at home 0.

## Why the signs lean this way

In the ideal [field update](../../unison_loom/connection.py), the central
field after service equals its value before service plus the gain and
the noiseless loop contribution. Subtracting the measured terms
cancels this entire centre, even when the gain on a competing seam
is nonzero. Thus $K_j=\operatorname{sign}(X-Y)$ where $X$ is the
oriented closing error times $q$ and $Y$ combines the corresponding
opening average error and loop error. These are independent centred
Gaussians. Eligibility can use the opening differences and gains.
The opening averages are independent of the differences. Errors on
the two signs can share a loop, so we score the average once.

Condition on the field centres, all comparisons through the transfers
at $t$, and the A seam and remaining competitor's closing priorities.
Leave the tested opening average and loop errors out of this information.
B ranks by decreasing $qC$. Write $c$ for the A threshold after
subtracting the tested seam's oriented centre. Let $r$ be 1 if
the remaining competitor precedes A and 0 otherwise. Presentation
$Q$ requires B to keep the deviation on every earlier comparison.
Independence of the fresh winners gives

$$
E[Q\mid X,Y]=2^{-r}(1-\tfrac12\mathbf 1_{X>c}),\qquad
E[K_j(1-2Q)]=2^{-r}E[\operatorname{sign}(X-Y)\mathbf 1_{X>c}]>0.
$$

Indeed $E[\operatorname{sign}(X-Y)\mid X=x]$ is odd and strictly
increasing. Its integral over the full symmetric distribution is
zero and the upper tail integral is positive at any finite threshold.
The A–B direction can be conditioned to favour return without changing
this calculation. This is an automatic response to a reading used
to set priority. B does not explicitly encode a message.

## Scores and controls

For each guess multiply its sign by $K$. Splits stay in the test.
The [fixed mixture](PLAN.md) averages products of $1+\lambda s$
over eight stakes, where $s$ is this bounded score. Under a null of
nonpositive conditional mean given eligibility and previous scores
of that test, each product has expectation at most one, also when
stopped at consent. Fresh errors and disjoint simultaneous meters
support the sequential comparison. We do not condition on whole
future histories or assume independent trips. Threshold 1,000 applies
only to the two pooled tests, giving a union bound of 0.002 under
their conditional nulls. Both tests reuse observations.

| Test | Opportunities | Correct | Wrong | Split | Natural log evidence |
|---|---:|---:|---:|---:|---:|
| Presentation | 12,353 | 3,648 | 2,385 | 6,320 | 130.83 |
| Actual return or miss, favourable offers | 6,166 | 1,814 | 1,172 | 3,180 | 67.13 |
| Early fixed minus | 12,353 | 3,068 | 2,965 | 6,320 | −0.65 |
| Comparison on a zero-priority seam | 12,353 | 6,128 | 6,225 | 0 | −3.66 |
| Later reference at B | 12,353 | 3,752 | 2,434 | 6,167 | 138.86 |

The control seam touches neither A nor B and starts the next write
with two singles. Its priority ignores the closing reading. The
control compares its closing to the next opening average. The
later reference replaces $O+g+F$ by the next opening average on
B's two competing seams. Its result is useful for checking the
electrical mechanism. The next average may only be read after
the return. Neither control enters the primary sign.

## 2b · What is timed?

These are consecutive contacts of the same two neighbours, with an
actual B close between them. Each origin's modular reference advances
$\pi/(6\log 3)$ per active write. No slot duration, speed, stationary
worldline or turnaround delay is calibrated. A return word need
not be timed at the end of its write. The comparison establishes
a local response and an identifiable transfer across one seam.
It provides no positive lower distance, light echo or gravity
measurement. See the [material delay bound](../paired_clock/Delay.lean)
and [clock and echo conditions](../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex).

## Replay

From the repository root with NumPy, SciPy and pytest,

```sh
d=model/candidate_laws/unison_thread/return_key
m=model.candidate_laws.unison_thread.return_key
python -m "$m.read" | cmp - "$d/results.json"
python -m pytest -q "$d/test_key.py"
```

With the original full archives, recheck both independent deliveries
and compare packet digests in a fresh directory.

```sh
work=$(mktemp -d)
python -m "$m.packet" ../runs/thread-L3-1513001/confirm ../runs/thread-clock-past-166 "$work/view"
diff "$work/view/hashes.json" "$d/view/hashes.json"
```
