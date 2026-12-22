# What does the clock read at the first return?

**A double and a vacancy give different frequencies at the same price.**
After a transfer from 0 to 6, count ready answers at 6 until the sign
moves again. Keep every earlier hold. At the return to 0 the probability
of another ready answer oscillates at **0.06781 radians per tick** for
the double and **0.08190** for the vacancy. The oscillations decay.
Allowing cancellation at a second contact changes both frequencies.

These are finite predictions of the [Duet lottery](../SPEC.md) on the
20-home graph. [Calculation](first_return.py) · [Receipt](first_return.json).
From the repository root run
`python -m model.candidate_laws.duet.openwave.first_return`.

## 2a · Two receivers and one local clock

Use the [cycle preparation](CYCLE.md). Give 0 load \(1+s\) and 13
load \(1-s\) for \(s=\pm1\). Repeat with the opposite
at 15 instead. Start all other loads single, with blank edges. Give
0 and 6 reserve 3.5 and every other home 3. Start 0 in the sharp
ground ray and the others in \(e_4\).

Match an initial 0 to 6 transfer, the first question of both homes,
with phase 4 at the new single at 0. Sum all work answers. The
probability of this launch is 0.03762558 in all four cases. Until
launch the other homes cannot fund another load transfer. Prior
questions elsewhere preserve the upper doublet D.

Begin the age count on 6's next question. A ready answer counts even
if a partner waits. Include the tick that ends the visit. Keep every
history after launch up to that exit. Compare two types of record.

* On return from 6 to 0, score readiness on **0's next question**,
  whatever its setting. The returning sign has reserve 3.5.
* On cancellation at 6 and 15, score **work answer 0 at 15** in that
  meeting. Both settings contribute. The hand that travelled with
  the sign is now measured on a single. This noisy hand detector
  has a different meaning from the sum of reserve payments.

For a specified age and exit, unsuccessful matches contribute zero
to the joint rate per opening. Divide by the rate of that age and exit
to obtain the conditional reading. The following table gives both at
age 20. The last two columns give conditional readings under controls.

| Opposite at | Traveller | Exit | Probability of this exit and age per opening | Reading | Launch coherence erased | No earlier hold |
|---|---|---|---:|---:|---:|---:|
| 13 | Double | Return | .00063247 | .807909 | .812528 | .810995 |
| 13 | Vacancy | Return | .00063247 | .808348 | .812597 | .812177 |
| 15 | Double | Return | .00001979 | .808574 | .814130 | .810995 |
| 15 | Vacancy | Return | .00001979 | .809016 | .814144 | .812177 |
| 15 | Double | Cancellation | .00003958 | .605703 | .538589 | .661881 |
| 15 | Vacancy | Cancellation | .00003958 | .610267 | .555570 | .658155 |

The erased preparation retains each score weight and removes coherence
between the ground and score-one components immediately after launch.
It keeps the exit and age probabilities. The last column instead selects
histories with no earlier accepted hold on 0–6. This changes the number
of qualifying histories. Neither control selects on the final mark.

## 1 · Sum the unobserved turns

Both spare halves are spent at launch. As in the [two-half test](row_04/CONFINED.md),
the only possible move is the refund on 0–6. If the opposite is
at 15, strict cancellation on 6–15 can also pay for itself. The
checker exhausts all 180 settings after launch. Until exit, the only
load turn on the sign is an accepted hold on 0–6. Home 0 stays in D,
including during quiet turns with its other neighbours. The opposite
sign at 15 stays in D as well. Their ready probabilities both remain
\(d=\exp[(\gamma-3)/16]\).

For each ready tick at 6 the probability of a joint ready load
question with 0 is \(h=(26/165)d\). This follows from the proposal
weights conditional on touching 6. The holder's own readiness
measurement is identical on every setting. Half these comparisons
give a hold and half a return. In the close case a second probability
\(h\) gives cancellation. Put \(c=0\) for 13 and \(c=1\) for 15. Thus

\[
r=(1/2+c)h,\qquad
P(\text{exit at }n\mid\text{launch})=(1-r)^{n-1}r,\qquad
\alpha=P(\text{hold}\mid\text{no exit})=\frac{h}{2(1-r)} .
\]

The event type at a tick has these probabilities for every previous
wait record. In particular, the nearby opposite sign removes some
histories before a later return. Among the surviving ticks, holds
then have increased weight. This selection accounts for the shift.

Let \(U\) be the launch turn on the triplet, \(\rho\) its output
from the ground ray and \(D\) the channel summing all waits up to
and including a ready answer. In the score basis \(D\) multiplies
entry \(ab\) by

\[
 \frac{R_a\overline{R_b}}{1-W_a W_b},\qquad
 R_a=\sqrt{p_a}\,e^{i(3-g_a)/16},\quad W_a=\sqrt{1-p_a},
 \quad p_a=e^{(g_a-3)/16}.
\]

This geometric sum preserves populations and multiplies the ground
to score-one entry by \(0.99660144\,e^{i/16}\). A hold acts on the
other end of the same contact with the launch setting, giving
\(U^\dagger\) on the sign. A return uses the reversed setting and
gives \(U\) up to a common triplet phase. Just before the exit action
the conditional density is therefore

\[
D F^{n-1}(\rho),\qquad
F(X)=(1-\alpha)D(X)+\alpha U^\dagger D(X)U .
\]

For the return, apply \(U\) and the ready effect at reserve 3.5.
For cancellation, average the two port-5 turns and read the noisy
ground effect at 15. The strict joint sign is unity on a triplet
paired with D. The checker independently sums the [pair instrument](../quantum/instrument.py)
over all unused outcomes, then tests sequences of waits and holds
on the executable.

### Which frequencies reach the detectors?

On the triplet \(U\) is the identity plus a multiple of one projector
of rank one, from [the port pulse](https://github.com/FloatingPragma/observer-patch-holography/blob/f74689009/model/candidate_laws/chime/ports.py). The ground
ray and its image span a two-dimensional space preserved by \(U\)
and the diagonal score filters. On its four density coordinates,
\(F\) has eigenvalues \(1,b,z,\overline z\), with \(b\) real.
For \(k=n-1\) each reading has the form

\[
 P_n=P_\infty+B b^k+|z|^k(C\cos(k\omega)+S\sin(k\omega)),
 \qquad \omega=\arg z>0 .
\]

| Opposite at | Traveller | \(\omega\) | \(\lvert z\rvert\) | \(b\) |
|---|---|---:|---:|---:|
| 13 | Double | .067805 | .991109 | .990416 |
| 13 | Vacancy | .081903 | .989613 | .993413 |
| 15 | Double | .071851 | .989640 | .989660 |
| 15 | Vacancy | .087770 | .987952 | .993044 |

Every listed detector has a nonzero oscillatory coefficient. The
receipt gives the coefficients. The code compares the mode expansion
against direct triplet evolution through age 101 within \(10^{-12}\).
These are computed probabilities. No free run was sampled here.

Decay here also follows without diagonalizing the numerical matrix.
On the two-dimensional active space \(D\) preserves diagonal entries
and strictly contracts coherence between the distinct scores. Equality
of Hilbert–Schmidt norms for an eigenoperator of \(F\) of modulus one
therefore requires a diagonal input. Equality in the convex mixture
then requires that this diagonal commute with \(U\). The turn mixes
the two basis vectors, leaving only scalar diagonals. This argument
uses the constant exit probability of this preparation and holds even
after conditioning on survival.

## 2b · A bound on the full recurring walk

There is also a qualitative result beyond these two-edge comparisons.
Use a [lone recurring sign](row_04/MOBILE.md), including the stage
after a cancellation leaves one sign. Count ready answers at its
successive holders, switching to the new holder on the question
**after** transfer. Keep the true settings and intervening histories
in the probability sum. After any fixed preparation, the mean of a
fixed bounded detector reading on the current ledger and hands or
on a fixed finite continuation at tick \(n\) converges as \(n\) grows.
This includes a receiver indicator or a fixed spatial weighting of
the next handoff probabilities. Here is the finite argument.

The ledger of loads, prices and edges has finitely many possibilities
at fixed total work. Keep one quantum density block per ledger on
the full tensor product of all hands. The conditional instruments
are linear on unnormalized blocks. Neither journal lengths nor
cumulative tick counts enter the [next comparison](../candidate.py).
Sum the maps of all histories to the next holder tick. This defines
a finite-dimensional completely positive trace-preserving map
\(T\). A tick occurs almost surely since each proposal touches the
holder with probability \(11/80\) and readiness has a positive lower
bound at the fixed budget.

At any ledger choose the holder \(i\) and one neighbour \(j\).
Use a single load setting on that edge repeatedly. Let \(R,W\) now
denote the ready and wait operators at each actual incoming price.
For \(m=2,3,4\) and \(l=0,1,2\), take \(m\) waits at \(i\), the first
\(l\) accompanied by readiness at \(j\), the rest by waits. Finish
with \(i\) ready and \(j\) waiting. All nine words leave the ledger
unchanged. Their Kraus operators, apart from positive proposal factors,
are

\[
 R_iW_j (W_iW_j)^m(R_j/W_j)^l .
\]

On the three distinct scores at each end the nine diagonal functions
span every table of values on the score pairs. Indeed a vanishing
linear combination, divided by \(R_iW_j\), at fixed peer score
is a polynomial in \(W_iW_j\) with powers 2 through 4. Dividing by
its nonzero squared argument gives a quadratic with three distinct
roots. All coefficients vanish. Each coefficient is in turn a
quadratic in \(R_j/W_j\), which takes three values of distinct
magnitudes. Thus the original combination was zero. The check
reconstructs identity at three example price pairs. The argument
uses only strictly distinct score probabilities between zero and one.

In particular identity is a linear combination of those Kraus
operators. Normalize the combination's coefficient vector and
complete it to a unitary change of Kraus list. One operator is now
a positive multiple of identity. This algebraic decomposition makes
no change to the probabilities summed over histories. Each ledger
therefore contributes a positive identity term on its own block.
Taking any smaller common coefficient over the finite ledger set gives
\(T=\epsilon I+(1-\epsilon)S\), with \(0<\epsilon<1\) and \(S\)
completely positive and trace preserving on the direct sum.

Every eigenvalue obeys \(|z-\epsilon|\le 1-\epsilon\). Only 1 can
have modulus one. Powers are bounded by trace-norm contraction on
Hermitian inputs, ruling out growing Jordan blocks at 1. Hence
\(T^n\) converges. A detector on a fixed finite continuation is a
linear functional of those blocks, so its mean converges too.
Keeping only histories before the first handoff or cancellation
retains the nine words and gives the same disk bound for the
trace-decreasing map on the continuing blocks. This last bound
applies to rates before dividing by any survival probability.

**Scope for OW-03 and OW-30.** The explicit return experiment shows
how unobserved turns change the measured beat at fixed elementary
phase advance. It leaves a transition of the local hand as an explanation.
The general bound gives no practical decay time, no convergence of
individual trajectories and no restriction on a reader that retains
the full turn sequence to reconstruct a phase. A calibrated rest
energy and a freely transported wavelength on the same excitation
are still missing. A damped matter wave or a different physical clock
requires its own comparison.
