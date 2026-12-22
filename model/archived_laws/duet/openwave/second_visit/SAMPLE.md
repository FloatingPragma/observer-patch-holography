# Independent draws through the second visit

Question 2a. Once the signed load reaches 6, how often do 0 and 6
agree on a refund, then a second joint change? What does the observer
carrying the sign answer on its **very next question**?

[The sampler](sample.py) draws 65,536 free continuations per orientation.
[The receipt](sample.json) keeps the full histogram of the stated
observables. It uses no fitted recurrence, expected hazard or predicted
tag frequencies. From the repository root run

```sh
python -m model.candidate_laws.duet.openwave.second_visit.sample
```

With `--write` it regenerates the histogram. The ordinary invocation
repeats the draw, audits the instrument and checks the saved counts.

## Reading the records

Start from singles with sign $s$ at 0 and $-s$ at each of 1, 4, 15,
16, and no seam. Give 0 and 6 seven reserve halves each, everyone
else six. Prepare $e_0$ at 0 and $e_4$ elsewhere. Condition on the
first fully approved question touching either 0 or 6 being the move
$0\to6$, with phase tag 4 at 0. Earlier refusals on sharp inputs
only change overall phases. Approved disjoint contacts preserve the
upper sector and the initial bills. The three possible launch work
answers give the same outgoing rays. The sample estimates probabilities
**conditional on launch**. It does not estimate the launch frequency.

Each row of `rows` is
`[sign, n, refundTag, m, cause, departureTag, nextReady, count]`.
A missing reading is coded −1. Count the observer's **own ready**
answers from just after arrival up to and including its exit. This
includes ready answers when a peer refuses. $n$ is 6's count and
$m$ is 0's count following a refund.

| Cause | Event | Next answer recorded |
| --- | --- | --- |
| 15, 16 | First visit ends in strict cancellation at that peer | None |
| −1 | After refund a change at one clock spoils the joint comparison | None |
| 0 | After refund the sign moves back to 6 | Observer 6, price 3 |
| 1 | Reserve moves from 0 to 6 | Observer 0, price 3 |
| 2 | Reserve moves from 6 to 0 | Observer 0, price 4 |

On a refund $6\to0$, retain 6's tag including 0 and 3. A successful
second comparison is the same event in both local records, with no
intervening change of loads, reserves or seam touching either clock.
Keep $m$ only on this shared exit. The miss bin merges all competing
changes and makes no comparison of the order of disjoint events.
On a second move retain 0's departure tag. Code the specified next
answer as 1 for ready and 0 for wait regardless of who else answers,
which question comes next, or whether any later move succeeds.

## Draw and audit

Enumerate all 180 settings with their native weights and run the
integer update for each on both visits. Before exit the approved
settings disjoint from 0 and 6 make no integer change. Their turns
stay within the upper sector at every other site. Every vector in
that sector has the same ready probability at the given price.
Conditioning the lottery on hitting at least one clock therefore
integrates the omitted offers exactly for this comparison. Faces
that touch both clocks are single draws. Every relevant peer gives
its own answer.

Update both hands under each readiness filter. Retain the full
turned vectors through every approved hold. The refund link is
scalar on each occupied block and the next outward link is blank.
On each move draw the receiving single's work answer, apply its
filter and draw the phase answer. In particular a tag 0 or 3 at 6
leaves a superposition there, which continues to affect later joint
approvals. After a shared exit, unrelated offers cannot change the
designated observer's hand or price before its next question. Its
ready probability is identical for every question at that point,
so the last draw integrates the question choice.

The sampler replays a representative event for each observed
combination of action, recorded tags and approval status through
`ExponentialRepair.compare`. It checks all participants' ready
probabilities, the retained work and phase distributions, the
two resulting rays where used and the next ready probability,
to absolute tolerance $10^{-12}$. These are implementation checks.
Only the counts in the histogram enter the observer comparison.

## Resolution

| Sign | Refunds | Joint moves | Debits | Credits |
| --- | ---: | ---: | ---: | ---: |
| + | 13,023 | 2,148 | 300 | 319 |
| − | 12,906 | 2,088 | 292 | 297 |

Pooling signs as a descriptive summary gives 3,570/4,236 ready
after a move, 481/592 after a debit and 485/616 after a credit.
The corresponding binomial standard errors are about 0.006, 0.016
and 0.016. The smaller reserve samples give a coarse check of the
price response. They do not resolve precise ratios within each
age and tag. This is a check of conditional free histories on one
prepared sphere. It supplies neither a common elapsed time nor an
independent spatial wavelength.
