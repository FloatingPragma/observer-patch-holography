# Which way does a charge move?

**A measured loop history can give the opposite preference from
the charge gradient.** Receiver 0 can identify eight first moves
on 1130007 where two meters resolve that difference. How often
can earlier readings predict such moves? The equal-weight test
failed. A test developed after seeing these records favours the
strong readings on just that sphere. We [froze it and ran one
more settlement](HELD.md).

## 1 · What happened at 752?

At label 3605 a double at 752 on 1130007 has an isolated choice.
Compare the spokes to 708 and 728, in that order, orienting the
readings by charge and address. Both gains on that write are zero.
Both accumulated gains are zero. The **first contact on 3606**
sends the double to 708 over edge 146. This says where it went
on one contact. It can move again before the close.

| Reading | Contrast favouring 708 over 728 | Model standard error | Simultaneous lower limit |
|---|---:|---:|---:|
| Gradient from the opening and current charges | −1.497 | Exact on these reports | |
| Opening and loop reports on 3605 | +17.970 | 2.653 | +5.357 |
| Closing guide on 3605 | +16.854 | Used in ordering | |
| Independent opening on 3606 | +18.956 | 2.449 | +7.312 |

The [two meter limits](before.json) both put the underlying
contrast above zero. Under the specified steering law, this
reverses the **conditional odds** of moving along those spokes.
The fresh choice can still keep the charge in place. This
comparison gives no determinism for the individual move.

## 2a · Choose a pair before the guide

Use the [five original histories](README.md) and their origin
clocks. At $2\le t<T$ after the contacts, take a double or
vacancy with singles throughout its two-step neighbourhood.
This charge already requires another write. For the ordered
incidence $D$ put $+1$ at the lower address and $-1$ at the
higher. Orient a spoke $e$ at $i$ by $q_iD_{ie}$ with $q_i$
the load minus one. Take the first pair in edge order with
equal oriented gain $f_t$ and equal oriented total
$J_t=\sum_{u\le t} f_u$. Use one pair per isolated home.

Take the oriented difference of the two entries throughout.
The charge-only contrast $g$ comes from the minimum norm
gradient with the same divergence as the reported transfers,

$$
D^\top(DD^\top)^+(q_t-q_{\rm initial}).
$$

The [independent audit](audit_exit.py) checks $DJ_t=q_t-q_{\rm initial}$.
A [second calculation](test_exits.py) fixes a different reference
home and uses [opening loads](initial.json) and the
[charge history](../journeys/survey.json) to reconstruct the
absolute contrast. This particular gradient is a rival model.

The guiding close $C_t$ orders the next contacts by
[Shuttle priority](../law.py). A positive first choice at
this isolated home beats the other two, zero-priority contacts
at its recipient. Both endpoints are untouched. The odd
split moves the charge with probability one half under the
fresh offer model. Record $+1$ or $-1$ for the first or
second spoke when it wins above zero. For the movement test
also require that the charge moves on that contact. Give all
other outcomes zero, including a third spoke win.

Of 15,730 opportunities, 13,699 have a positive first choice.
Of these, 5,644 choose the third spoke, 8,055 choose from the
selected pair, and 4,002 actually move on that pair. The
[margin check](initial.py) found no positive ties on either
copy. The smallest positive winning margin is $1.87\times10^{-6}$.

### Forecast before seeing either guide

Write $Y_t$ for the opening mean at label $t$ and $Z_t$ for
the measured loop combination. In [the balance](../cycles/METHOD.md)
the opening index is shifted by one. Use the earlier average
$A=(Y_t+C_{t-1})/2$ and forecast $x=A-BZ_t$. The equal gains
cancel. Test also $Y_t$, $A$ and the correction alone.

The [first test](EXIT_PLAN.md) scores equality of preference
on all pairs. It also tests the wider class of models preferring
the direction of the gradient or allowing equality whenever
$xg<0$ and $|g|>10^{-8}$. The latter condition uses only
information before the guiding close. With exchangeable fresh
errors, swapping the errors maps any strict win by the less
favoured spoke to a win by its counterpart. The third score
and threshold are fixed. The fair offer halves both move
probabilities. Hence for any stake $0\le b<1$ the factor
$1+b$ for a hit, $1-b$ for a miss and one otherwise has
conditional mean at most one under the specified null.

Eligible stars use disjoint steering and winner draws on a
write. Multiply the factors on all opportunities through
consent, then average over the ten fixed stakes. This gives
an e-value. The original comparison shares 1% over 160 tests,
including reverse directions on all pairs and meter checks
using odd targets after even predictors.

| Start | Opportunities | Hits / misses with $x$ | Log e on all | Hits / misses when $x$ opposes $g$ | Log e there |
|---|---:|---:|---:|---:|---:|
| 717002 | 3,639 | 548 / 353 | 18.46 | 174 / 171 | −0.40 |
| 818010 | 1,435 | 207 / 147 | 2.99 | 72 / 62 | −0.06 |
| 919006 | 2,428 | 349 / 235 | 8.44 | 121 / 119 | −0.38 |
| 1020040 | 3,352 | 512 / 368 | 8.94 | 164 / 183 | −0.68 |
| 1130007 | 4,876 | 846 / 437 | 60.76 | 267 / 207 | 2.02 |

The threshold is 9.68. On the opposed subset, **none** of the
[original predictors](exits.json) clears it on first rank or
first movement. The additional [strength test](WEIGHT_PLAN.md)
was designed after seeing individual cases. It averages over
six minimum strengths and eight stakes, keeping the selection
before the guide. Only 1130007 clears $\log(3000)=8.01$.
For $Y_t,A,x$ the [motion scores](weight.json) there are
18.30, 26.77 and 20.50. At $|A|\ge2\sqrt6$, 141 opposed
opportunities give 50 hits, one miss and 90 other outcomes.
The threshold component alone is descriptive. This retrospective
pattern motivated the [fresh test](HELD_PLAN.md).

## 2b · How much does the field change the odds?

The [calibrated comparison](ODDS_PLAN.md) asks a narrower
question. Suppose the contrast of the guiding means is $h$.
Reveal the two guiding readings unordered and the third
competitor. For a positive pair win, assigning the larger
reading to one spoke or the other leaves the gate unchanged.
With absolute gap $d$ and independent variance-three Gaussian
errors, the density ratio of those assignments gives

$$
\log\frac{P(\text{first spoke moves})}{P(\text{second spoke moves})}
=dh/3
$$

conditional on that information. [Odds.lean](Odds.lean) proves
the density identity, cancellation of the common fair split,
monotonicity and the implication from a positive sum to an
individual improvement. The noise law and the contact
hypotheses enter separately.

Test $h=g$ against $g+\lambda(A-g)$, and separately replace
$A$ by $x$. The directional likelihood uses the unordered
gap, never its sign as a predictor. Outcomes outside the
comparison have factor one. Average the products across eight
specified strengths. This forecast conditions only on inputs
available through the unordered guide and the third value.

Separately, measure the sum of directional log odds changes
$\sum m d(h-g)/3$ on actual moves $m=\pm1$. Substitute the
untouched opening $Y_{t+1}$ for $h$. Conditional on preparation,
opening differences and steering errors, the motions and weights
are fixed, and the standard error is $\sqrt{6\sum(d/3)^2}$.
Here the opposed subset uses **actual** $mg<0$. Conditioning
on motion is legitimate for this detector. It would invalidate
a prospective hit rate. This sum differs from the log likelihood
ratio of trajectories.

| Start | Motion log e with $A$ | Motion log e with $x$ | Meter z on moves | Meter z where $mg<0$ |
|---|---:|---:|---:|---:|
| 717002 | 14.84 | 16.29 | 6.55 | 2.87 |
| 818010 | 1.54 | 3.72 | 1.85 | 0.41 |
| 919006 | 17.67 | 21.58 | 4.59 | 3.32 |
| 1020040 | 16.14 | 11.95 | 6.36 | 5.44 |
| 1130007 | 214.98 | 205.99 | 33.24 | 27.98 |

Four histories reject that calibration even after sharing 1%
across the [40 tests](odds.json) and the first 160. Thresholds
are 9.90 for log e and 4.06 for absolute z. The shortest history
stays unresolved. Adding the latest loop correction does not
consistently improve prediction.

### Which part of the field can those eight moves measure?

The [central balance](../../unison_loom/BALANCE.md) implies
$E_t=J_t-\sum_{u\le t}Bz_u$ from the quiet opening, where
$z_u$ is the mean of the measured loop combination. The tie
in $J_t$ cancels the first term in the contrast. Thus the
measured difference of means is entirely the cumulative loop
contribution under that identity. This inference uses the
reported ties and calibrated electric measurements. It
requires no readout of the simulator's electric arrays.

First the [next openings](local.json) resolved eleven opposed
moves. For a [second measurement](BEFORE_PLAN.md), omit
$C_{t-1}$ because it helped select the current order. With
the tie in $f_t$, $Y_t-BZ_t$ and $Y_{t+1}$ independently
estimate the same $h$ for each selected move. The first
contrast has variance $6+(39/25)\|B_a-B_b\|^2$ for oriented
rows. The shared corner contributes twice in the difference.
The second variance is six. Opening means are independent of
their own differences under the supplied errors. Loop readout
errors never affect the appointments. Dependence across pairs
is allowed.

Subtract 4.75343 standard errors for a one-sided comparison
at $0.01/10000$ across both readings of every movement.
Among 1,596 opposed moves, ten clear the earlier limit,
eleven the later one, and [eight clear both](before.json).
All eight occur on 1130007. The count is retrospective and
depends on the specified calibration. The limits cover meter
noise, excluding any systematic error in the assumed law or
units. Earlier test families retain their own quoted cutoffs.

This link establishes field-dependent preference through
order at the observed inputs. Fixing the order, incoming
loads and winner leaves no extra bias in the split.
Other history-dependent explanations remain possible.
A source with universal gravitational coupling, a free
inertial mass and a radial coordinate remain open.
