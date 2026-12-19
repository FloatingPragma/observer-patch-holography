# Can receivers forecast a remote reading at the return?

**2a · Observer measurements.** In [the far test](MIRROR.md)
the sign was recoverable with the transfers disclosed through
the last target. Cutting them off at the return left the distant
measurements unresolved. Here the receivers make a shorter
forecast. Can they distinguish the two patterns at rings that
touch none of the sending homes, with every later transfer
hidden? The final law has not been found.

## 1 · Substrate

Use 128 fresh paired Unison Spindle and Loom preparations from
L2-1634093 through L2-1761093 in steps of 1000 with the [same
Collider and delivery checks](DESIGN.md). Count the common field
once. Settlement makes the reports available to homes 0 and
319. Test forecasts with a fixed cut in the report order.

Use launches at reports 2, 8, 14, 20, 26, 32, 38 and 44 when
both visits are available. At each use **all** compensated
choices in the [induced matching](../../unison_loom/LATE_SIGNAL.md).
Require that reversing the group together keeps the intermediate
stop flag. Otherwise skip that group. Verify rejoining loads,
the same gains except the two offsets per contact and the
same selection on reversal. Check both legal repair orders.

## 2a · What the receivers get

Disclose the layout, initial opening contrasts and transfers
through the return with the selected offsets removed. Show
the two possible allocations, the original and the simultaneous
complement, ordered by the first selected bit. This supplies all
relative signs inside the group. Hide which allocation occurred.
Each receiver computes the four ring channels under both
allocations through lag five, with zero further drive.
Lag one is the opening after launch and lag two the opening
after the return. The predictions use no suffix or stop length.
Grade available reports only. A case needs lag two. Keep all
truncated windows.

Exclude **every** corner belonging to any sending home. For
each test pick the closer prediction in total squared error
over the retained rings and channels. Resolve an exact tie by
predicting the allocation with first bit zero. Never drop ties
from the sign count. Publish ties and the counts per launch
report. Test three regions with one-sided binomial tails at
0.01/3 each.

* All retained rings over lags two through five.
* The same rings at lag two only.
* Over lags two through five restrict further to rings at least
  two corner adjacencies from the incident corners of every
  selected contact.

The launch schedule separates all windows. Test the sharp null
that flipping the current group has no effect on the specified
answers for any prefix. Given the other draws and relative
signs the chronological decision may depend on earlier bits.
The current bit stays fair, since a whole group flip preserves
the selection, availability and all later transfers. This
supports a pooled sequential sign test. The windows are not
independent preparations. Also show the fraction of correct
decisions when restricted to the first decision of each start.

## Design choices

An exploratory use of the [two previous clock panels](OFFSET.md)
found 334 correct out of 569 first signs on rings outside the
two homes using lags two through twelve, with 7 abstentions.
At distance at least two the count fell to 298. A second pilot
on the [64 calibration starts](results.json) tried reversing
all compensated contacts together at reports 2, 16, 30 and 44.
It gave 88 of 143 with lags two through five. These explorations
informed the region, mask, grouping and horizon. Neither enters
the fresh test. The near test needs its own assessment even if
the far reading remains unresolved.

**2b · Scope.** A positive result predicts a sign-sensitive
component of a field after compensation. The data are common
settled reports. No sender controls a bit, and no elapsed
time, physical separation, free particle or depth is inferred.

## Why repeated launches can share a history

Fix all other comparator choices and magnitudes. Within each
selected group also fix which signs agree with the first sign.
The [two-visit argument](MIRROR.md#why-the-hidden-sign-is-fair)
applies simultaneously to the induced matching. Every affected
home has just one selected partner and no neighbour belongs to
any other selected pair. Intervening contacts preserve their
gains. Both the selection and the restored loads are invariant
under a group reversal. Two consecutive selected reports are
at least six apart. Hence the reversible choices in different
blocks form a product. In particular the existence of the
last window does not reveal the signs in the earlier ones.

The [reader](returns.py) orders each pair of possible drives by
the first bit. Complementing the group leaves the ordered pair
unchanged. Both forecasts get the same prefix before launch.
At lag two there is no future transfer in the measured ring
mean. Beginning at lag three the zero future drive is a
prediction choice. The actual field continues to receive the
actual transfers until settlement.

For the sharp null fix the other draws including the meter
errors. Up to the last answer of the current window the next
group cannot influence a reading. The current decision can
therefore depend on earlier group signs only. Given a pattern
of correct and incorrect decisions, reconstruct the first
sign by taking or reversing the first decision. Repeat with
that prefix to recover every subsequent sign. [Lean checks
both inverses and preservation of length](ReturnSigns.lean).
With $n$ graded groups and fair initial sign words there are
$\binom{n}{k}$ words with $k$ hits among the $2^n$ possibilities.
This explains the binomial probabilities even though the
forecasts share a history.

This proof conditions on a fixed set of eligible windows,
including those that yield identical forecasts. Dropping
zero scores after seeing a prefix would need a separate
argument. [Tests](test_returns.py) exhaust all assignments
of three groups on one archived history and check the first
possible response with an independent loop calculation.

## What did the receivers predict?

**The shorter forecast misses on the new recordings.** The
[128 paired histories](return.json) give 523 scored groups.
Of 1,024 possible blocks, settlement removes 149, another 351
lack a qualifying contact and one has no target after the return.
The reversal keeps the stop flags in all selected cases. Eighteen
of the 523 have only part of the four-opening window.

| Rings and openings | Correct | Ties included | One-sided tail | First decision per start |
| --- | --- | --- | --- | --- |
| Outside the senders, lags 2 to 5 | 267/523 | 0 | 0.331 | 76/128 |
| Outside the senders, lag 2 | 271/523 | 0 | 0.216 | 61/128 |
| Distance at least two, lags 2 to 5 | 252/523 | 3 | 0.809 | 62/128 |

Each tail exceeds 0.01/3. The first-decision column describes
a subset. The test grades all the windows. The earlier hint
from a single reflected contact at a longer horizon remains
exploratory. The new comparison changes the preparation and
the forecast window together, so it leaves the reason for the
difference unresolved.

For example, at report 2 of L2-1634093 five contacts qualify.
In order 11, 317, 5, 370 and 116 their signs are 0, 0, 0, 1
and 1. The outside forecast favours the complement. The first
opening alone favours the recorded pattern. Each group in
[the sign table](return.json) lists contacts, actual bits and
three decisions in table order. Positive predicts first bit
one, negative predicts zero and a tie is recorded as zero.
For each scheduled report the summary lists hits, decisions
and ties.

## How much could the instrument detect?

As a separate diagnostic after grading, hold the launches and
transfer history fixed and consider fresh ring errors. Let $D$
be half the difference of the two predicted traces, $B$ their
midpoint and $s$ the true sign in $\{-1,1\}$. With the actual
drive, the calibrated field equation predicts ring mean $M$.
This last calculation sees the suffix. It supplies no forecast
or detector answer to the sign test. The [noise calculation](return_control.py)
gives the model probability of a hit on those same addresses,

$$
\Phi\left(\frac{s\langle D,M-B\rangle}{\sqrt{3}\lVert D\rVert}\right).
$$

The formula follows by projecting independent variance-three
ring errors on $D$. For $D=0$ use the fixed tie decision.
The calculation checks $M=B+sD$ on every first target.
The windows are disjoint, so the conditional variance of the
hit count sums $p(1-p)$ across decisions. These are calculated
sensitivities. The measured counts use the original errors.

The test needs at least 293 correct decisions. Convolving the
individual two-outcome distributions with the same launches,
backgrounds and meter variances gives the following diagnostic.

| Region in the order above | Expected hits | Standard deviation | Chance of reaching 293 |
| --- | ---: | ---: | ---: |
| Outside | 281.50 | 11.09 | 16.06% |
| First opening | 265.88 | 11.43 | 0.99% |
| At least two steps | 268.30 | 11.04 | 1.41% |

The instrument has little sensitivity at this threshold even
if the calibrated equation and noise law hold. The result
leaves room for an effect below this resolution. It gives no
measured range or speed.

### Can another classifier recover more from the first opening?

For one group, fix its disclosed prefix and relative signs.
On the first target the two possible means are exactly
$B+D$ and $B-D$ in the calibrated equation. The covariance
is three times the identity. With fair prior signs the log
likelihood ratio at reading $y$ is $2\langle D,y-B\rangle/3$.
Choosing the larger likelihood maximizes the probability of
success point by point. Its sign is precisely the first-opening
decision used here. Projecting the noise along $D$ gives the
optimal success probability $\Phi(\lVert D\rVert/\sqrt{3})$,
including one half when the two means coincide.

The average of those ceilings over the recorded prefixes is
50.84%. The limit concerns one sign at a time with these
outside rings and these disclosed settings. Later prefixes can
depend on earlier choices. The limit does not cover joint
inference with later reports, additional instruments or a
different preparation. At later openings the forecast omits
subsequent transfers and loses the optimality argument.

## A bound for any background

**2a · One compensated choice.** At the first opening after
the return, no classifier with the specified settings and
outside rings can exceed **51.652%** success for one fair bit
on Level 2. This bound holds uniformly over initial opening
contrasts, other transfers and launch report. It also holds
if the background is revealed perfectly, provided the bit
remains fair and the target errors stay independent. The
calculation uses the stated Gaussian meters and the exact
unitary [contact equation](../../unison_loom/connection.py).
The final law has not been found.

Use the Frobenius norm throughout. Set $h=1/3$. The drive
generator $Y$ has three entries $i/3$ and two entries $-i/2$,
so $\lVert Y\rVert=\sqrt{5/6}$. For anti-Hermitian $A,B$,

$$
\lVert e^A-e^B\rVert\le \lVert A-B\rVert.
$$

Integrate the derivative of $e^{(1-s)A}e^{sB}$ and use unitary
invariance on both sides. Changing the allocation changes the
electric drive by $\pm Y$. After its first drift only the
selected link differs, by at most $h\lVert Y\rVert$.

For several simultaneous choices let $n_i$ count the selected
links incident on corner $i$ and $m_i$ its valence. A loop at
$i$ can therefore differ by at most $n_i h\lVert Y\rVert$,
by replacing one unitary factor at a time. This holds in either
orientation and with any starting point on the ring.

Consider a retained corner $j$. Neither it nor any of its
links was touched by the launch. During the return each such
link has the same transfer in both branches. The gradient on
the link between corners $i,j$ gets equal contributions from
$j$. Its other contribution can differ by at most
$(6/m_i)n_i h\lVert Y\rVert$. Indeed the force takes the
anti-Hermitian traceless part, an orthogonal projection for
the real Frobenius inner product. The common frame change
preserves the norm. The force update and the next drift each
supply another factor $h$. Thus the loop at $j$ can differ
by at most $h^3\lVert Y\rVert b_j$ where

$$
b_j=\sum_{i\sim j}\frac{6 n_i}{m_i}.
$$

Taking the two complex traces increases the norm by at most
$\sqrt 3$, by Cauchy–Schwarz on the blocks of sizes three and
two. The same factor is the noise standard deviation per real
channel. Consequently the first-opening success probability
is at most

$$
\Phi\left(\frac{h^3\lVert Y\rVert}{2}
          \sqrt{\sum_{j\ \mathrm{retained}} b_j^2}\right).
$$

For a single contact its incident corners $x,y$ have exactly
two common neighbours, the third corners of the sending
triangles. All four are excluded. The remaining neighbour
lists are disjoint. Each endpoint contributes
$(m-3)(6/m)^2\le3$ to the sum of squares for $m$ five or six.
Hence the argument of $\Phi$ is at most $\sqrt5/54$.
[Address checks](first_bound.py) verify the adjacency premise
on all 480 contacts. For the 523 actual groups the corresponding
geometric bounds average 52.045% and reach at most 54.559%.
The [sensitivity replay](return_control.py) checks the mean
separation against the bound on each group.

## What would improve the measurement?

For one contact the conditional information about the sign in
this reading is at most $5/(2\cdot54^2\ln 2)<0.001237$ bits.
To see this, compare each Gaussian to the Gaussian with the
midpoint mean and the same covariance. Their mean relative
entropy in nats is $\lVert D\rVert^2/6$. Subtracting the
relative entropy of the mixture to the midpoint Gaussian
gives the mutual information, so the former is an upper bound.

Even with identical means on repeat and independent errors,
90% accuracy from this one opening would require at least 958
independent meter copies. The Gaussian separation grows with
the square root of the number of copies. That number is a
necessary condition for this hypothetical instrument. Multiple
deliveries of one journal supply the same errors. Repeating
the whole preparation with a new sign also answers a different
question. The bound leaves later readings and other preparations
open.

## Replay

Use the [standalone Collider procedure](README.md#replay).
The plan at `af292a1d2` preceded generation.
The two earlier panels are the [local turn](../registration/LOCAL_TURN.md#replay)
and the [return recordings](OFFSET.md#why-did-it-fail).
For the two exploratory counts add
`--pilots temp/surface-first temp/held temp/returns` to the
`return_control` command below.

~~~sh
p=model.candidate_laws.unison_spindle.surface_memory
python -B -m "$p.returns" temp/surface-return --generate "$LDC"
python -B -m "$p.return_control" temp/surface-return
python -B -m "$p.first_bound" temp/surface-return
cd Lean && lake env lean ../model/candidate_laws/unison_spindle/surface_memory/ReturnSigns.lean
~~~
