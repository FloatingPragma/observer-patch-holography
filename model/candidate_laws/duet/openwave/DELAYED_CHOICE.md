# Reading a moving vacancy after a late choice

**The late question found 3,446 right answers, no wrong answers
and 170 misses.** Home 6 sent a vacancy to 0. Only after that
comparison did an independent draw choose the question at 0–1.
Home 1 used its own phase tag when the vacancy met its opposite.
The signed score was **.952987**, above a bound of **.866026** for
any strategy which measures the unknown input before that choice
and keeps only a classical message. These are sampled repairs of
[Duet](../SPEC.md) with trusted quantum inputs and two specified
addresses. The bound depends on that trust.

[Reader and generator](delayed_choice.py) · [All sampled answers](delayed_choice.json.gz)
· [Scores](delayed_choice.json) · [Continuation to 9](POLARIZED_RELEASE.md).
Run `python -B -m model.candidate_laws.duet.openwave.delayed_choice`
from the repository root. Append `--replay` to regenerate the draws.

## 2a · What the two receivers see

Prepare L0 with a vacancy at 6, a double at 1, singles elsewhere,
blank edges and prices 3.5 at 6 and 0, 3 elsewhere. Other hands
are $e_4$. Choose a fair basis $a$ and a fair bit $x$ at 6,
independently. In the upper doublet prepare

$$
|\psi_{ax}\rangle=U^\dagger V_a^\dagger |e_{3+x}\rangle,
\qquad U=U_0(\pi/6),\qquad V_a=U_1((2a-1)\pi/6).
$$

Here $U_p$ is Duet's port turn. The preparation compensates the
known rotations. Neither label is given to the recipient. All four
inputs have exactly the same score and price.

1. On 0's first question propose a load comparison with 6 at
   setting 0. A transfer leaves 0 vacant and 6 single, both at
   price 3. Record success or failure **before** choosing the next
   setting. Keep every trial.
2. Draw a fresh fair bit $b$. On 0's second question propose a
   load comparison with 1 at setting $b$. This is 1's first
   question. When the two signs cancel, 1 records both the work
   outcome and the sharp phase tag. Guess one on tag 4 and zero
   on tags 0 or 3. Every failure to cancel scores zero. No
   work outcome is selected.

The test scores right as $+1$ and wrong as $-1$ on departures
with $a=b$. The setting never determines whether the first
comparison succeeds. The two addresses and initial direction
are supplied in this calibration. Under the free lottery, matching
these two addresses on the consecutive lists of 0, 6 and 1
through each home's last comparison, with the final setting free,
has probability $169/41875$ before answers. The factors are
$(13/1200)/P(\text{touch }0,1,6)$ and
$(13/600)/P(\text{touch }0,1)$. No free waiting-time estimate
comes from the calibration.

## 1 · The transmission prediction

Write $s=e^{(\gamma-3.5)/16}$ and $d=e^{(\gamma-3)/16}$.
The probability of departure is $s^2=.895614$. An upper hand
undergoes only a scalar filter on either readiness answer.
The departure turn carries $U|\psi_{ax}\rangle$ to 0. Both
incoming edges were blank. At the meeting with 1 the joint
minus sign is global on these inputs. The second turn therefore
delivers $V_b V_a^\dagger e_{3+x}$ to 1, and every work
filter is scalar on its upper doublet. The native analyser
distinguishes $e_4$ from $e_3$ by the two tag groups above.
The second contact succeeds with probability $d^2$.

For opposite settings the squared overlaps of the bases have
diagonal $3/4$ and off-diagonal $1/4$. In fact the port-1
doublet projector has equal diagonal entries, so comparing the
two turns gives $\cos^2(\pi/6)=3/4$ on the diagonal. The checker
computes the overlaps from the actual inverse turns. Thus the
aligned score is $d^2$ and the crossed score is $d^2/2$. A
random sign on the $e_4$ amplitude at 0 just after departure
removes the off-diagonal mean there. This **changed operation**
predicts $(3/4)d^2$ for both choices since the two axes project
onto the detector axis with cosine $\cos(\pi/6)$.

## 2b · A classical message bound with misses

Suppose before the question a strategy can use any quantum
measurement on one unknown input with independent auxiliaries.
Allow a classical message of any size, shared randomness, and
selective refusal of departure. All later answers must depend
only on classical information and the fresh setting. No second
copy, correlated label, shared entangled resource or surviving
quantum memory may bypass this restriction.

Compress each successful message to its effect on the input,
proportional to $I+r\cdot\sigma$ with $\|r\|\le1$. In either
basis the fair bit averages to $I/2$. Thus even after any
selection by this message, both bases remain equally likely.
After matching the independent question, let $n_0,n_1$ be the
two Bloch axes. With the best guess for each message, including
the option of abstaining, the conditional signed score is at most

$$
\frac{|r\cdot n_0|+|r\cdot n_1|}{2}
\le \sqrt{(1+|n_0\cdot n_1|)/2}=\sqrt3/2.
$$

The overlap table gives $n_0\cdot n_1=1/2$. A measurement on
the bisector attains the bound with a perfect answering device.
Discarding the final misses would invalidate this argument.
If a controller sees $a$ early it can read the bit in the
correct basis before the choice. A simulation allowed to send
the classical description of an input ray can also reproduce
these records. This test concerns the stated interface.

## Recorded comparison

Of 8,192 trials, 818 did not depart. The two other groups exhaust
the remainder. The control continues the same departures with a
random phase flip and fresh output draws. It provides no additional
independent launches.

| Setting | Right | Wrong | Miss | Score | Prediction |
|---|---:|---:|---:|---:|---:|
| Aligned | 3,446 | 0 | 170 | .952987 | .953376 |
| Crossed | 2,653 | 920 | 185 | .461150 | .476688 |
| Aligned after dephasing | 3,050 | 402 | 164 | .732301 | .715032 |
| Crossed after dephasing | 3,117 | 453 | 188 | .708888 | .715032 |

For the primary group, an independent-trial Hoeffding interval
at 99% has radius .05414. Given its size, the probability of a
score this high under the classical bound is at most
$1.16\,10^{-6}$ in this sampling design. This conditional calculation
assumes independent trials, with no access to the random seeds or
adaptive selection across trials. This checks a modeled
channel. It gives no experimental evidence about physical
laboratories or about unrestricted classical simulations.

The compressed archive keeps basis, bit, first event, query,
primary final event, flip bit and control final event. Each event
has its shared result and all local replies in native order.
The first two replies are the readiness marks in increasing home
order. Work tags precede phase tags. Seed 20261221567 supplies
separate streams for inputs, late choices, primary readings,
flips and controls. The primary and control share the recorded
query. Only recorded answers enter the score.

The [polarization test](ROTATION.md) still lacks a spatial rotation
calibration and the required full-turn sign. The [three-level
test](COHERENT_TRANSFER.md) asks what can be transported even
without a final cancellation. These comparisons support a quantum
description of a moving sign. They do not establish an electron,
a physical spin axis, Bell nonlocality or free radiation.
