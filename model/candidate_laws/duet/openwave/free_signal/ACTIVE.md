# A charge resolves the remaining ambiguity

**One signed probe makes a different prediction on each of the 180
pairs of openings.** It crosses the chosen contact on the first new
question with probability between 6.839% and 7.512% in one arm and
zero in the other. The first question may be a wait or a different
offer. The comparison counts these as misses. It needs no earlier
journey, work label or individual edge value in the detector.

[Native tests](active.py) · [Receipts](active.json) ·
[Matched passive histories](PASSIVE.md) · [Source classes](CLASS.md)

## 2a · The preparation and the prediction

Use the L0 test in which two cancelled pairs can leave the same
twelve signed sums. Hide the individual seams and earlier journals.
With singles alone even future detector and price records can agree
in distribution. In a **new opening**, include one additional sign
$t$ from the start at an untouched home $b$, on reserve 3.5 with
hand 4. The earlier two-pair preparation uses the very same contacts.
The new sign takes no part in that writing. This is a comparison
with extra matter. Nothing is inserted after settlement.

An example uses these two writings, specified by the original pairs
before adding the probe.

| Arm | Vacancies | Doubles | Spare half units after writing |
|---|---|---|---|
| A | 1, 2 | 0, 5 | One each at 1 and 2 |
| B | 3, 9 | 1, 2 | One each at 1 and 2 |

Prepare 4 with the extra sign. Use a directed half transfer 2→1,
then 1→0, and an approved probe move 4→0. Home 0 now has price
three. The two arms have the same loads, prices, local question and
tick counts and all twelve signed sums. Ask whether the sign next
moves to 1. A second experiment reflects the choice of outer home.
Use transfers 1→2 then 2→3, and a probe move 4→3. Ask about 3→2.

| Probe route | $t$ | A on ready moving offer | B on ready moving offer |
|---|---:|---|---|
| 4→0→1 | −1 | Arrives at 1 | Unfunded |
| 4→0→1 | +1 | Unfunded | Unfunded |
| 4→3→2 | +1 | Unfunded | Arrives at 2 |
| 4→3→2 | −1 | Unfunded | Unfunded |

On arrival the two participating observers match a single at the
old home and the deviation $t$ at the new one. The incoming moving
reserve was three. The arriving reserve is 3.5. Reversing only the
probe sign kills the response in each case. These are comparisons
of positive native histories with the preparation, contact and
approval specified. The next test removes the last two choices.

## 1 · Why this works for every pair

Call the two adjacent central homes $x,y$. In A each of the two
original doubles has a neighbour in that pair. Pick one such outer
home $a$, with $x$ its central neighbour. A has recorded a positive
unit from $a$ to $x$, possibly through an odd movement followed by
a strict comparison. B has recorded zero on this edge. The alternate
test uses one of B's two original vacancies. Its mark is a negative
unit in this orientation in B and zero in A.

Give the probe an approach $b$ adjacent to $a$ outside both centres
and their four external neighbours. Use the
[padded preparations](PASSIVE.md). Pay $y\to x\to a$ and move the
probe $b\to a$ across a fresh edge. The moving price loses one half.
For the next move $a\to x$ let $e$ be the old signed write in that
direction. The squared cost changes by

$$
(e+t)^2-e^2=1+2te.
$$

On the written arm the opposite probe refunds one half to **each**
participant. On the blank arm both need one spare half. The other
probe sign costs three halves on the written arm. Home $a$ has none
to spend. The hold always costs zero. The rule checks both possible
settings, so only a refund can give the movement in this test.
The checker takes both probe signs at both gates in both arms of
each pair, 1,440 direct comparisons in total. The smallest probability
of an exact selected preparation including settings and tags is
$2.86\times10^{-32}$. The following rates are conditional on preparing
the comparison. These rare paths do not estimate its natural incidence.

## 2b · An unsteered first question

Start counting at $a$ after the probe arrives there. Give the next
questions to the ordinary lottery. Test only **its first local
question** and score an arrival across $a$–$x$ on the specified moving
setting. Every earlier question without $a$ leaves the sign there.
All other loads are single. Any newly profitable face must include
the approach edge and therefore $a$. No earlier question changes
an edge. Reserve can move elsewhere, including at $x$.

The moving setting has weight 13 among 165 questions at $a$.
Readiness is sampled separately at the two ends. All hands are in
the upper sector, including through any intervening quiet turns.
The price at $a$ is three and the total spare reserve is at most
three halves. For $3\le Q_x\le4.5$ the conditional chance on the
refunding arm is

$$
\frac{13}{165}\exp[-(3+Q_x-2\gamma)/16].
$$

These bounds survive averaging over the unseen history. On the other
arm the response is impossible because $a$ has no spare half. Waits
are retained even when the other home answered ready. Take eight
fresh continuations for each of the 360 gate and sign choices that
target a refund, in each arm.

| First local question | Arrived | Blocked | Target with a wait | Other | Total |
|---|---:|---:|---:|---:|---:|
| Refunding arm | 211 | 0 | 29 | 2,640 | 2,880 |
| Blank arm | 0 | 224 | 31 | 2,625 | 2,880 |

The predicted mean number of arrivals is between 196.97 and 216.33
in the first row. The observation is 7.33% with estimated sampling
error about 0.49 percentage points. The zero in the second row
follows from funding, independently of the sample.

For OW-01 and OW-20 this identifies the sign of a unit trail by a
change in free movement at equal initial prices. It gives a physical
distinction within the model between the two
[otherwise ambiguous preparations](PASSIVE.md). A ledger of signed
passages with the same local funding rule predicts the result.
Identification with the electron's charge, an independently measured
separation and an inverse-distance law with unfitted strength are open.

## Keeping all preparation outcomes

The **movement contrast** needs no special work or tag outcome.
Repeat each specified preparation question only through refusal,
allowing all approved detector results. The prices, loads and writings
at release remain the same. Each prescribed approval occurs almost
surely because readiness is bounded below on this finite budget.
Absolute question counts and hand sectors can now differ. This test
therefore has a weaker matching condition than the padded passive
comparison.

Regardless of the two hands' sector weights, readiness at price $Q$
is at least $\exp(-Q/16)$. Thus on the refunding side the first-question
chance is at least $(13/165)\exp(-7.5/16)>.04930$. The upper bound
.07512 and the impossibility on the blank side stand. These are
bounds on probabilities, so the sample proportion may lie outside.

[All-outcome replay](unselected.py) · [Refusals, tags and first questions](unselected.json)

| Probe | Arm | Openings | Preparation refusals | First-question arrivals |
|---|---|---:|---:|---:|
| 4→0→1, negative | A | 256 | 302 | 20 |
| 4→0→1, negative | B | 256 | 288 | 0 |
| 4→3→2, positive | A | 256 | 300 | 0 |
| 4→3→2, positive | B | 256 | 332 | 23 |

The preparation uses directed questions through the first move from
4. All 1,024 continuations use the ordinary lottery from then on.
The 43 arrivals in 512 refunding runs are about .8 binomial standard
deviations above the upper endpoint's expectation of 38.46.
