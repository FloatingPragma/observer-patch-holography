# Can two local counts read the work of one transfer?

**Home 0 counts its ready answers before the transfer. Home 1 counts
its own afterwards.** With the balances hidden, the counts identify
a gain of half a unit on cancellation and a loss of half a unit on
ordinary transport in all eight preparations. One bit of the phase
answer at 1 also predicts how many payments home 2 receives.

These are controlled continuations on the complete Level 0 sphere of
[Duet](../SPEC.md), a candidate law. The final law remains open.
The measurement costs almost all the coherence of the original clock.

[Reader](work_clock.py) · [Experiment](work_readings.py) ·
[Counts and receipts](work_readings.json) · [Controls](test_work_clock.py)

## 2a · What the receivers count

In each window ask for 65,536 half payments from an empty neighbour.
The donor has reserve 3, the floor. No payment goes through. The
holder counts every ready answer, including those with a waiting
partner. The holder's price stays fixed and no port turns. The
instrument takes the native half-unit grid, floor, scores and response
curve as calibrations. In this experiment both prices lie from 3 to 5.

Use the [local instrument](INSTRUMENT.md) with its usual opening hands
and blank seams. Prepare a double or vacancy at 4 and its opposite at
1. For the control move the first sign to 0 in the opening, leaving 4
single. All other loads are single. Give 4 a reserve of 4 or 4.5,
give 0 and 1 each 3.5, set the other homes to the floor and put the
remainder of 380 at 13.

1. Supply the funded 0–4 setting that exchanges the two hands. The
   hand from 4 arrives at 0. Read the first window at 0 with donor 6.
2. Transfer one unit of load across 0–1 by the same setting in the
   two arms for each sign. In one arm the two signs cancel. In the
   control a sign and a single trade places. Both deliver the hand
   from 0 to a receiving single at 1. Read the second window at 1
   with donor 2.
3. Forecast the change from the counts. Allow a second reader the
   additional bit that the phase answer at 1 belongs to {1, 2}.
   Forecast both prices. Check the hidden bills and count payments
   from 1 to 2 and from 0 to 6 until each donor reports empty.

The controller retries after waits, with no other proposals. A retry
limit of 512 aborts a replay on exhaustion. No trial hit the limit.
The settings and the quiet windows are supplied. The detector has no
load, internal ray, offer order outside those windows or payment as
input. Match the two lists at the accepted 0–1 contact. Neither home
uses the other's mark count as its own elapsed time.

| Sign at launch | Transfer at 0–1 | Ready at 0 | Ready at 1 | Phase in {1, 2} | Price change | Payments to 2 |
| --- | --- | ---: | ---: | --- | ---: | ---: |
| Vacancy | Ordinary | 62,102 | 64,014 | No | −0.5 | 0 |
| Vacancy | Ordinary | 54,376 | 56,124 | Yes | −0.5 | 1 |
| Vacancy | Cancellation | 56,043 | 54,269 | Yes | +0.5 | 2 |
| Vacancy | Cancellation | 54,488 | 52,568 | Yes | +0.5 | 3 |
| Double | Ordinary | 56,019 | 57,735 | Yes | −0.5 | 0 |
| Double | Ordinary | 51,124 | 62,059 | No | −0.5 | 1 |
| Double | Cancellation | 56,015 | 54,289 | Yes | +0.5 | 2 |
| Double | Cancellation | 60,217 | 58,157 | No | +0.5 | 3 |

The fourth ordinary transfer shows why the internal score matters.
The ready count increases by 10,935. The receiving analyser can
change which hand score a long count resolves. Treating the score
as fixed would overestimate the price drop.

The edge grows from zero to one in magnitude. Each hand pays half
of its squared cost. Adding back this independent charge gives one
released unit on the arriving side of a cancellation and zero on an
ordinary crossing. Home 6 receives two half payments on cancellation
and none on ordinary transport. These readings measure the
[work of stopping](../openwave/STOP_ENERGY.md) in calibrated Duet
units. The price belongs to the whole portable account. Interpreting
it as inertial or rest mass would require a separately identified
body, recoil, physical ranges and proper time.

## 1 · Why the counts suffice

Write $Q$ for the reserve and $g$ for a score in $\{0,1,\gamma\}$,
where $\gamma=(3+\sqrt5)/2$. At fixed $Q$ the two diagonal answer
operators give a word with $k$ ready answers in $n$ questions
probability

$$
\sum_g w_g p_g^k(1-p_g)^{n-k},\qquad p_g=\exp((g-Q)/16).
$$

Here $w_g$ is the incoming weight of the whole score space. This
follows by multiplying the diagonal effects and summing the donor's
answers. It holds for arbitrary input hands. The count has a mixture
of binomial laws. Replacing the mixture by a binomial at the mean
rate would give the wrong uncertainty.

On port 1 the turn preserves the score-one plane. In the
[port construction](https://github.com/FloatingPragma/observer-patch-holography/blob/f74689009/model/candidate_laws/chime/ports.py) the two opposite triplet
projectors sum to $I-nn^\top$ for the unit axis $n$ of port 1.
This is the triplet part of [Duet's score](../candidate.py).
The pulse acts separately on the two projectors and on the doublet.
It therefore preserves the plane. The link, joint sign and work
filters do too. The swap carries that plane to home 1.
The receiving phase analyser reports 1 or 2 exactly on that plane.
All waits preserve the distinction. Summing over the other results,
the bit therefore labels the same class in both windows. The
[operator check](test_work_clock.py) tests both signs, both transfers
and every detector branch. Conditioning on a finer phase answer
could mix the other two scores. The proof uses only the coarse bit.

Choose the closest allowed rate to each fraction. Keep every pair
of corresponding prices whose score-one bits agree. If the changes
disagree or no pair survives, report no answer. To see uniqueness
when both rates are identified correctly, write $B=Q-g$. A doublet
gives a value off the half grid. If either window has this value,
both scores are determined because neither can be one. Otherwise
the two scores are equal, so $\Delta Q=\Delta B$. The individual
prices can remain ambiguous. For example $Q=3,g=0$ and $Q=4,g=1$
give identical rates. The bit resolves that last ambiguity. The
tests exhaust all 125 compatible score and price pairs on this grid.

### Finite errors

An error or abstention requires crossing a midpoint between distinct
rates in at least one window. For a binomial of size $n$ and rate
$p$, round the upper midpoint count towards the mean to $k>np$.
With $z=k/n$ and $D=z\log(z/p)+(1-z)\log((1-z)/(1-p))$, the upper
tail is at most

$$
\frac{\exp(1/(12n)-nD)}{\sqrt{2\pi n z(1-z)}}
\left(1-\frac{(n-k)p}{(k+1)(1-p)}\right)^{-1}.
$$

Apply Stirling's factorial bounds to the first mass. Each successive
ratio is at most the first ratio. Reflect the lower tail to use the
same bound. Maximize the sum over the allowed rates and add the two
window bounds. No independence between windows is needed. With
counts alone the error is below 0.025 per trial. With the bit it is
below $2\times10^{-11}$. These are model calculations for completed
protocols with retries until admission. The eight trials check the
reader against actual receipts. They cannot establish those small
error rates empirically.

### Removing the upper price limit

A separate stopping rule in exact arithmetic works at any finite
half-grid price. Count questions $T$ up to the $r$th own ready
answer. Within each mixture component $T$ is a sum of $r$ geometric
waiting lengths. For one such length $G$ and $t<1$,

$$
E\exp(tpG)=\frac{p}{\exp(-tp)-1+p}\le(1-t)^{-1}.
$$

Thus $\Pr(|\log(pT/r)|\ge a)\le2\exp[-r(a+e^{-a}-1)]$ by exponential
bounds on the two tails. Decode $16\log(T/r)$ to the nearest
allowed $B$. The minimum distinct spacing is $\gamma-5/2$. Take
$a=1/280$ so $32a$ is smaller than that spacing. With $r=2^{22}$
the combined error is below $1.1\times10^{-11}$. This calculation
gives no uniform bound on the number of questions. The eight runs
use fixed windows.

## Where the reading fails

**A different port.** On 0–6, take a vacancy at 0 with $Q=3.5,g=0$
or a single with $Q=4.5,g=1$ in level 1. Put a double at 6 with
hand level 4. Both initial rates use $B=3.5$. Choose the transfer
to the lower address. The phase answer 1 at 6 has positive
probability in each case and leaves $Q=4,g=1$ there. Conditional
on that answer, both count laws and the extra bit agree exactly.
The two changes have opposite signs. This control uses an empty
neighbour at each end. It excludes perfect inference from those
records on that port.

**Loss of phase.** After one window the surviving magnitude of an
off-diagonal term, summed over all records even with each known
phase undone, is at most its initial magnitude times
$(\sqrt{pq}+\sqrt{(1-p)(1-q)})^n$ for the two rates $p,q$. Multiply
the diagonal amplitudes and sum the absolute values over words.
For scores 0 and 1 this factor is below $1.2\times10^{-43}$ on
the five prices. This limit concerns the ensemble, including the
probability of every postselection.

The conflict extends to any stopping rule on these empty offers.
For a fixed score 1 the prices $Q$ and $Q+1$ give the same two
record laws as scores 0 and 1 at price $Q$, in reverse order.
If a decision separates the two prices with error at most $\epsilon$
on each, the overlap of the two record laws is at most
$2\sqrt{\epsilon(1-\epsilon)}$ for $\epsilon\le1/2$. Apply
Cauchy–Schwarz separately to the two decision sets. The same
bound limits retained coherence at fixed price. A device that
reads this balance accurately cannot also preserve an arbitrary
incoming phase by correcting known turns.

## Replay

Run the following from the repository root with the pinned Python
dependencies. The first command checks the analysis, including a
second binomial calculation and short runs. The second executes all
1,048,576 empty offers and checks the eight receipts. Each SHA-256
covers one byte per question with the holder's ready bit in position
zero and the donor's in position one. Seeds index the preparations in
table order. Numerical builds can differ on a seeded draw.

~~~sh
python -m pytest -q -o consider_namespace_packages=true model/candidate_laws/duet/quantum/test_work_clock.py
python -m model.candidate_laws.duet.quantum.work_readings
~~~
