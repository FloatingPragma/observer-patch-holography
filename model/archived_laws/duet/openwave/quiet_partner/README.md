# Observer 6 reads a quiet partner

Duet L0 · 22 December 2026 · 1, 2a and 2b · OW-03, 06, 08, 27 and 29

**Observer 6 sees the same cancellation rate in two preparations.
What changes is the answer it gets when the pair disappears.** The
difference survives removing every question at 6 that names the
changed home. Comparing one more recorded sign with observer 15
separates two accounts that make identical predictions at 6 alone.

[One turn direction](TURNS.md) · [Two contacts together](MIXED.md) ·
[What two early readings can establish](EARLY.md) ·
[Earlier comparison with unequal losses](../face_clocks/README.md)

## 2a · The comparison

Observer 0 releases a double or a vacancy to 6. Give homes 1, 4
and 15 the opposite type. Put one more opposite at 10 or 12.
Neither has a direct edge to 6. Only 10 can turn with 15. All
other loads are single. Start with blank edges, reserve 3 except
3.5 at 0 and 6, score ray 0 at home 0 and ray 4 elsewhere.

Keep openings where the first joint approval touching 0 or 6
moves the sign from 0 to 6 and leaves tag 4 at the new single
at 0. Sum all work labels. This preparation has probability
.046917920. Earlier refusals stand. From launch, count every
question at 6 through the first change of its load, including
the last question. Call the count $n$. Count ready answers
separately as ticks. There is no intervening face requirement.

The load returns to 0 or cancels at 15. Keep both outcomes.
On cancellation, 6 reads the incoming hand **from 15**. Observer
15 receives the traveller. This direction matters when comparing
the [traveller's own clock](../face_clocks/PHASE.md) to the
memory its partner brings to the same event.

| Extra home | Launches | Cancellations | Tag 4 at 6 | Predicted fraction on cancellation | Observed |
|---|---:|---:|---:|---:|---:|
| 10 | 131,072 | 87,128 | 81,008 | .928700 | .929759 |
| 12 | 131,072 | 87,131 | 85,536 | .981485 | .981694 |
| 10, excluding face 4 | same starts | 47,626 | 45,193 | .947554 | .948914 |
| 12, excluding face 4 | same starts | 47,979 | 47,121 | .981485 | .982117 |

The last two rows retain strict exits with no question on face 4
from opening through departure, even a refused one. This removes
the only face where 6 directly sees one of the two placements.
The predictions use the original launch denominator for qualifying
cancellations, .366240 in both arms. Only the tag fraction conditions
on those hits. We use 6's own questions, answers and terminal record
given the selected launch. A delivered journal can of course reveal
the placement.

These are [simulated draws](sample.json) from the [conditional
lottery](sample.py), 65,536 per sign and location. The sampler draws
earlier refusals, all relevant turns, subsequent questions at 6,
and both local detector outcomes. It checks 128 retained histories
against the full instrument. [Comparison](compare.py) and
[counts](compare.json) include both terminal settings and five age
groups. The largest absolute discrepancy across the pooled age and
total fractions for cancellation and tag 4 is 2.17 reference standard
errors, for the frequency of qualifying cancellations without face 4
at 10. These overlapping summaries are descriptive.

## 1 · Why the loss law agrees

At the floor, any unequal comparison of a sign with a single
on a blank edge fails the reserve test. Two like loads can turn
quietly. At 10 the extra sign therefore permits turns with 15.
At 12 it cannot. Every such spectator remains in the upper
doublet. At fixed price the two readiness filters there are scalar.

After launch a ready answer at 6 has one refund setting and two
strict settings. Each has probability $a=13d/165$, with
$d=\exp[-(3-\gamma)/16]$ the partner's ready probability. An
additional approved setting holds the sign at 6 and turns it.
All other questions leave its filtered hand in place. Couple the
proposals, all readiness draws and all traveller turns between the
placements. The traveller, the readiness words, the exit and its
setting match through departure. The work distribution at 6 is
$(2,2,11)/15$ on either exit. Refund tag 4 has probability .957630
in both arms. The cancellation probability is exactly $2/3$.
Neither the other loads in every snapshot nor the final phases
are required to agree.

The [integer and detector check](settle.py) follows all 180 settings
and projects the native joint detector onto the incoming sectors.
The [receipt](settle.json) gives 219 and 221 transient integer records
respectively, each admitting an immediate strict repair. Every such
offer has a uniform positive chance of approval since the board and
price range are finite. This proves almost sure settlement including
continuations after a refund. The 434 and 438 terminal records have
stable faces and three remaining signs of one type. Five rounds of
previous-version neighbour union deliver every home record. These
rounds supply no elapsed time.

## 2a · A forecast before looking at the turns

Use lottery weights in units of 1/1200. Let $A=200.486200$ be the
weight of any approved question touching 0 or 6 before launch.
After launch the weight of any question touching 6 is $T=165$.
An approved quiet contact at 10–15 has weight $H=26d^2$ with the
opponent at 10 and zero otherwise. The detector contrast
$C=2P_6(4\mid\text{no turn, strict})-1=.962970332$ is common to
both strict settings. Write $c=\cos(\pi/6)$ and $L=H(1-c)$.

The two fair quiet directions average the initial upper population
contrast to $c$ times itself. Summing the geometric number of
approvals before launch and before each question gives

$$
2P_6(4\mid n,\text{strict})-1 =
C\frac{A}{A+L}\left(\frac{T}{T+L}\right)^n.
$$

This holds for either sign, either terminal setting and any fixed
sequence of 6's readiness answers of that length. The intervening
quiet questions preserve the probabilities of those answers. At 10
the two multipliers are .98370551 and .98027023. Dropping all
prelaunch turns would predict .935801 overall. Rejecting face 4 from
the opening adds its **refused** weight 3.495517 to $A$ and retains
the fraction $A/(A+3.495517)$ of launches before considering later
questions. After launch, veto the whole face weight 25 in the
survival calculation. Each gap still ends at the next question at 6.

For completeness take the [first-visit calibration](../second_visit/visit.json).
Write $R,W$ for ready and wait maps, $U$ for the launch turn on
densities, and $x$ for the launched traveller. The positive survival
map and the strict weight at age $n$ are

$$
K=(1-b)(R+W)+a(U^{-1}R-4R),\qquad
s_n=2a\,\mathrm{tr}(R K^{n-1}x).
$$

Here $b=0$ or $25/165$ under face exclusion. The geometric sum
$\sum_{n\ge1} z^n s_n=2az\,\mathrm{tr}[R(I-zK)^{-1}x]$ at
$z=1,T/(T+L)$ gives the two needed totals. The [forecast](forecast.py)
and [receipt](forecast.json) use this reduced calculation. An
independent sum over the traveller and partner together in the
original score basis agrees to $10^{-12}$.

## 2a · Do waits count?

Among strict exits, fix the sign, terminal setting and exact number
of ready answers. If these suffice, the non-4 tags are exchangeable
between records with and without waits within each group. Compare
the number on records containing waits to the convolution of the
conditional hypergeometric laws. This test and the following rate
inference omit the pooled $n\ge40$ bin, 19 and 21 strict exits.

* At 10 the count is 3,785 versus 3,550.56 under exchangeability.
  The one-sided tail is $1.37\times10^{-13}$. Counting questions
  predicts an excess of 221.54 against the observed 234.44.
* At 12 it is 747 versus 751.86, upper tail .621.

The difference belongs to the partner's exposure. A wait does
not need to advance the traveller's own relative phase to give
the partner another opportunity to turn.

A separate estimate uses just tag 4 and the question count. Divide
the contrast on ages 5–39 by that on ages 1–4. Given the observed
ages this ratio of mean contrasts equals the ratio of the corresponding
averages of $z^n$. It increases strictly with $z>0$ and removes the
unknown initial contrast. Invert the two group means to estimate $z$.
The Bernoulli exponential bound $N D(\hat p\|p)\le\log(16/.01)$
defines simultaneous 99% intervals for the eight conditional means
by a union bound. It applies to different success probabilities
within a group by concavity of the log moment generating function.
Invert the endpoints in the least favourable directions.

| Contacts used | Inferred multiplier per question | Simultaneous interval |
|---|---:|---:|
| 10 | .980894 | [.977426, .984300] |
| 12 | .999941 | [.998436, 1.001421] |
| 10 without face 4 | .980488 | [.972944, .987559] |
| 12 without face 4 | 1.000533 | [.997017, 1.003682] |

At 10 the calibrated turn angle gives an estimated .1454 approved
quiet turns per gap, interval [.1191, .1724]. The direct lottery
predicts .1502. The estimates leave the null at 12 unconstrained
by a physical cutoff at one.

## 2b · What the observers can agree on

The measured prediction concerns the two ends of a shared
cancellation. A [single direction from 15](TURNS.md) tests a
stronger implication. A [second contact](MIXED.md) separates
the response from the sum of two independent responses. A local
orientation memory accounts for all these records. The upper
doublet, port turns, sharp opening and prices are supplied by the
[specification](../../SPEC.md) and preparation.

The [rest-frequency implication](../../../../../Lean/Geometry/InternalClockRestFrequency.lean#L427)
still needs an independently identified rest energy. The
[clock comparison](../../../../../Lean/Geometry/SourceClockRateAlongWorldlines.lean#L10)
still needs a proper length calibration. The two strict settings
are internal directions. No spatial spin standard, outgoing
radiation channel, transverse travel speed or source-dependent
range follows here. No row changes grade.

For a specific [fixed-volume stationarity](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/StationarityReadout.lean#L35)
control take two independent launches. Hold the launch sign fixed
and choose the location independently with the same mixing fraction
each time. Read only refund, strict 4 or strict other. With $u$
the tag-4 probability on cancellation their probabilities are
$r=(1/3,2u/3,2(1-u)/3)$. Given the unordered pair of reports,
the entropy of their order is $\ln 2\, (1-\sum_j r_j^2)$, since
only unequal reports have two orders. It varies strictly with the
mixing fraction because $u>1/2$ and its two endpoint values differ.
The coupled question, readiness and payment records through departure
have a fixed distribution. Any proposed area based solely on those
records has zero variation here. This rules out balancing that
particular conditional entropy against that area in this family.
The choice of a physical region, its volume and the identification
of its entropy remain open. Full journals preserve order within
each launch.

Run from the repository root to replay every calculation and draw.

~~~sh
python -B -c "from model.candidate_laws.duet.openwave import quiet_partner as q; q.verify()"
~~~
