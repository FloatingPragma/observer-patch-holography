# Does the winning face retain any polarization?

**Yes, very weakly.** With equal outer prices the share of face 7
differs from one half by $2.58\times10^{-10}$ for two of the terminal
tags. One spare half at a receiver changes the baseline by .00721.
A stronger reading is available to [one home on its own clock](DECODE.md).
Both effects follow from a common admission test and the subsequent
changes in price.

[Free continuation](race.py) · [Numbers and bounds](race.json) ·
[Independent interval check](certificate.py) · [Finite implications](Race.lean)

## 2a · What changes at 4 and 8?

Use either the [conditional preparations](FUNDED.md) or the
[controlled preparations retaining all outcomes](RETRY.md). At the
strict comparison 2 and 3 each record one ready tick. From here onward
use the original [Duet lottery](../../SPEC.md) with every refusal,
quiet turn, empty offer and price transfer. There are no further
load changes. Only groups 0 and 7 can pay. Either payment leaves
every group stable by the [one-unit calculation](TRIGGER.md).
The shared receipt identifies which group paid. No common clock is
needed.

At 3 distinguish tag 4 from a tag in {0,3}. The latter two give
identical future readings, by [block preservation](LOCAL.md). Let
$q$ be the chance of tag 4. **For every event below** its probability
is $qP_4+(1-q)P_{03}$. This holds even if the whole payment history
is used. One classical bit at the meeting screens every later answer
from the launch ray, at the same funding. Earlier preparation
records are excluded from this statement.

| Extra half after meeting | Face 7 wins given tag 4 | Given 0 or 3 | Given 0 or 3 with turns disabled at 3 |
|---|---:|---:|---:|
| None | .50000000000000 | .50000000025831 | .50000000000000 |
| At 4 | .50720998621588 | .50718758345763 | .50718705580615 |
| At 8 | .49279001378412 | .49281242415478 | .49281294419385 |

The last column changes only quiet turns at 3 after the meeting.
On tag 4 the same control leaves the second column unchanged.
A reflection fixing 2 and 3 exchanges the groups and interchanges
4 with 8. It preserves all price and approval rules in the upper
sector. It also preserves them for the lower sector in the control,
where the ground score stays fixed. Hence the exact halves without
the extra deposit in these two cases. With native quiet turns, 3–4
uses axial port 1 while 3–8 uses port 0. Only the former preserves the
ground direction. The reflection then fails for the lower component.

## 1 · How a common factor changes the final split

At a given prior record, let $x,y$ count the spare halves on
faces 0 and 7. Put $z=e^{-1/32}$. The probabilities of those
payments on the next proposal are $g z^x$ and $g z^y$, with
the same $g$ containing the response of 3's current hand evaluated
at the reserve floor, four upper responses at that floor and the
proposal probability $25/1200$.
The odds for 7 are exactly $z^{y-x}$ regardless of that common
factor. This explains the [fresh-question result](POLARIZATION.md).
With prices fixed throughout the race, any succession of common
factors gives exactly those same odds for the eventual winner.

But a reserve transfer can change $y-x$ before either payment.
The chance of reaching that transfer depends on the common factor.
Consequently equality of the initial odds does not imply equality
after continuation. With $m=2$ or $3$ spare halves the eventual
odds lie in $[z^m,z^{-m}]$ by the theorem `odds` in [Race.lean](Race.lean).
No independence of successive questions is assumed.

## 1 and 2a · Certifying the probabilities

All hands except at 3 give scalar ready probabilities at known
prices. At 3 keep a three by three Hermitian effect and one upper
scalar. Probability on a hand is its expectation of that effect.
No truncation in the number of questions or the hand's phase is
needed. There are 210 or 1,540 possible allocations of the spare
halves. Form a separate equation $V=r+KV$ for each target.

* For the face 7 share, stop at either payment and score one on 7.
* For the [local tests](LOCAL.md), stop at the first question or
  first ready tick of 4 respectively, or at a successful payment on
  7, whichever comes first. Score one only on a two-half gain by
  4 at its mark. An earlier success on 7 makes this gain impossible.
  Thus each score can be read solely on 4's own list.

Here $r$ is the chance of an immediate hit and $K$ sums continuing
branches with their probabilities. On functions of the current
prices and normalized hand it is positive, maps zero to zero and
maps a constant to itself times the probability of continuing.
An expectation over the conditioned hand pulls back through each
measurement by $M^\dagger V M$. The probability of stopping is
at least

$$
 \delta={50\over1200}\exp[(4\gamma-15-m/2)/16]>34/1200
$$

because either active payment stops each test, with four upper
participants and one score at least zero. Thus the chance of still
running after $n$ proposals is at most $(1-\delta)^n$. This is a
tail bound for the sum, without interpreting proposals as a clock.

The solver includes each lottery setting and iterates over transfers
after summing the same-allocation terms. A second calculation in
112-bit ball arithmetic starts with those trial effects rounded to
exact Hermitian matrices. It reconstructs the lower turns directly
from the three icosahedral directions and $e^{\pm i\pi/6}$. Instead
of reusing the solver's arrays it groups proposals by incidence.
For example, 165 out of 1200 touch 3 and 80 touch both 3 and 4.
If a proposal touching 4 stops the local test with probability $t$
then the weight left for the unconditioned measurement at 3 is
$165-80t$. The checker replaces all joint-ready branches that
actually move a price, turn 3 or pay a face.

For **every allocation** the sum of absolute entries of the
residual matrix, after division by 1200, is below $10^{-13}\delta$.
This bounds the error of the equation on every normalized hand.
The [Lean residual theorem](Race.lean) bounds the error of a
bounded trial value by the uniform residual divided by $\delta$.
The true expectation is in [0,1] and the finite table is bounded.
Including the conversion to reported numbers, each conditional
probability in the table is within $2\times10^{-13}$.
Lean checks the implication. Python checks the model coefficients
and residuals. These are computed probabilities, with no claim that
a finite sample could resolve the tiny equal-price difference.

**2b · OW-08 and OW-29.** Both groups include the meeting homes.
The result establishes no propagation between separated stations.
No physical polarization axis, radiative energy split, Maxwell speed
or identification with a photon follows from the winner.

~~~sh
python -B -m model.candidate_laws.duet.openwave.flight.race
cd Lean
lake env lean ../model/candidate_laws/duet/openwave/flight/Race.lean
~~~
