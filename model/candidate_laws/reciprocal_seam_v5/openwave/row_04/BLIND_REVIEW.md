# Independent check of the one-holder forecast

**OW-04 · 2a.** I can reproduce the [blind comparison](BLIND_MEMORY.md).
Any one of the 38 holders can use its own earlier charge records on
fresh copies to predict the other homes' later frequencies. The
unknown is the preparation at the first observed list end. The
observer still needs the [registered path](FIELD_SITES.md), initial
electric reference, charge contrast, fixed exterior and ordered
[release rule](../../SPEC.md#release-and-detection). The claim concerns
the position of one distinct charge with the corresponding link
readings. It gives no hidden colour, unique preparation history or
absolute age. The simulated trials supply activation, copies and
ideal local meters.

## What the local measurements resolve

The observer asks once, or asks twice and counts **miss then hit**
per attempt. Every miss leaves the unobserved positions coherent.
For the projector $P$ on a local hit and one complete list $U$, I
formed the second effect as $K^\dagger K$ with
$K=P U^{s-t}(I-P)U^t$. Copying a full position and retaining just its
yes/no summary would change this operator. All settings require the
same input mixture at relative zero. The held copies travel freely
until the destination question.

I exponentiated the [native generators](test_field_release.py) in all
32 compatible colour sectors. After removing traces, the effects
span 8 real dimensions on three homes and 24 on five at every
reader. Direct projections of complex pure and mixed inputs agreed
with the [decoder](blind_memory.py) within $10^{-13}$. The
[192-bit interval test](test_blind_memory.py) proves the rank and
the eight-stop calibration for all inputs. Conditioning limits how
well one can answer a given question from finite counts.

The lower bound on distinct gaps is sound. On mixtures of stationary
modes a single-time question supplies one scalar. At each new gap,
hit then hit is fixed by that scalar and the known return rate.
Normalization of each first-answer branch leaves at most one more
independent scalar. Hence at least $d-2$ gaps are needed to resolve
all $d-1$ stationary weights. This addresses complete recovery with
these questions, leaving open shorter tests for particular forecasts.

**2b · Why order matters.** Take case 1 of the [records](field_sites.json)
with a sharp start at 1573534092. Exchanging leaves 1573534081 and
1573534086 by a permutation $R$ reverses the two contacts. The
alternative list has matrix $RUR^{-1}$. Both the input and the
central question are invariant under $R$, so *every* central charge
history at list ends agrees, even with repeated questions. At list
eight the two leaf probabilities .057735 and .353741 exchange places.
The actual contact records fix the order. A receiver lacking that
calibration could not infer it from this local experiment alone.

## How strong is the control?

I regenerated the [receipt](blind_memory.json) exactly. All 1,376
withheld checks passed, with largest absolute discrepancy .001283
rounded up. The separate hit-then-miss test excludes static placements
with faithful nondisplacing meters. The three-question test compares
two endpoint hits with and without an unread middle question.
Independently minimizing the two effects over inputs gave probabilities
above .02004 for a flip and gains above .00605 for the middle question.
The interval tests certify the stated .020 and .006 floors.

One can quantify the disturbance a classical account would need.
Assume the middle choice cannot affect the first report or select
different preparations. Average the first $n-2$ single-time rates
to estimate the initial hit probability $p$ for that same uniform
choice of stop. Let $g$ be the increase in the two-hit rate per
attempt. Then $g/p$ is the change in the final yes probability
conditional on a first hit. In any coupling of the two protocols
on those histories, at least that fraction of final answers must
differ.

For a separate simultaneous check include these 76 first-hit means
alongside the original 1,528 comparisons. With $N=2^{22}$ independent
trials per setting put $e=\sqrt{\log(2\cdot1604/10^{-6})/(2N)}$.
Weighted Hoeffding and a union bound give, across the 76 banks,

$$
\min \frac{\hat g-\sqrt{2}e}{\hat p+e/\sqrt{n-2}} > .1938 .
$$

The smallest value occurs at 1912450362 on the uniform control
($\hat g=.0669999$, $\hat p=.333155$). This excludes an undisturbed
classical history and limits any proposed small disturbance. A
classical device allowed to remember the questions and change its
future answers can sample the corresponding conditional laws.
Stationary launches can also have constant unmonitored frequencies.
The comparison establishes predictive access on this calibrated
instrument without identifying a microscopic mechanism.
