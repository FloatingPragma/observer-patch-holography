# Can two registers measure the same release?

**Level-indexed repair v0.1 · Level 0.** Registers 28 and 31 can ignore
every payment they exchange, count other payments in their own journals
and still follow one release together. The largest difference on 283,327
matched payments was 9.15 units. Moving the source made both instruments
underestimate a release by about 31%. Their agreement survived.

For unknown sources the [panel theorem](PANELS.md) gives an exact
criterion for bounded error, even with ordered payment records.
**Six readers suffice and five cannot suffice** on this chart.
The [larger charts](PANELS.md#larger-contact-charts) require 120 readers
on Level 4 and 246 on the bounded Level 202 patch.
The [anonymous survey](SURVEY.md) recovers the contacts from local
records, finds the same minima and predicts fresh payment sequences.

The [clock comparison](clocks/README.md) follows two disjoint groups
on the Level 0 and Level 1 settlements. They recover an exact count.
On the pooled books the fourth root of the raw event count gives
less time for a whole interval than its parts require.
At four widely spaced readings even freely reweighting those entries
cannot make that clock additive. At closer spacing the
[two readers](clocks/DIAMONDS.md) can each fit a clock and disagree
on the weights of the same events.
Two contacts with matching early calibrations reverse the order of
their third receipts when one hidden grant moves. An extra message
recovers the order while leaving the relative travel times open.

These measurements concern funding under level-indexed repair, the law
in the [synthesis paper](../../../flagship/from_observer_consensus_to_standard_physics.tex).
A quiet register can wait without any of these counters moving.
Elapsed time and a physical energy scale remain open.

[Plan and follow-ups](PLAN.md) · [Calibration checks](test_dose.py) · [Replay](#replay)

## 1 · What runs

Use the [Collider's Level 0 opening](https://github.com/muellerberndt/large-defect-collider/blob/87b8d947ec9a925f1cfc03938951d7f7b4cc3b9a/docs/kernel/level-indexed/inputs.json)
with 38 working registers, two inactive registers and collector 40.
After clearing stock four, keep one resident per working register and
the resulting hands. Add all grants before settling again. Use the
priorities of 1541 and 1542 separately.
These openings differ in their hands as well as their receipt priorities.
The comparison does not isolate a priority effect.

The [replay](replay.mjs) checks the specified opening hypotheses against
the [four archived releases](https://github.com/muellerberndt/large-defect-collider/blob/87b8d947ec9a925f1cfc03938951d7f7b4cc3b9a/docs/player/level-clocks-data.js).
The two opening lengths and credit counts and every subsequent payment
opcode match on both books for all four releases. The new settlements
use the pinned kernel. It starts the labels and auxiliary pages afresh.
Only the payment opcodes are compared with the archive. Equal opcodes
need not identify unique opening hands.

## 2a · Measuring a release without the shared contact

At each register let $D$ and $C$ count debits and credits at its two
other doors. The [reader](read.mjs) uses

$$
A=0.75D_{28}+1.38C_{28},\qquad R=7.77D_{31}-5.64C_{31}.
$$

Keep both $R$ and its local running maximum $B$, including zero.
The negative credit price has a reason. Every incoming door at 31
receives fewer payments per unit from source 2 than from source 0 on
complete turns. No positive weighted sum of those receipt counts can
give the same nonzero rate for both.

### Derivation and deterministic error

Let $L=3I-\mathrm{Adj}$ on the [working chart](contacts.json) and
$G=L^{-1}$. On complete turns $G_{is}$ gives turns at $i$ per grant
at $s$, by conservation. The two outside debits per turn and one
receipt per turn of each outside neighbour give the two responses
$(2G_{is},G_{js}+G_{ks})$ for $s=0,2$. Requiring unit reading on both
determines each pair of prices above. The chart and the allowed source
set are calibration inputs. The pure releases check that calibration.

To bound unfinished turns put payment weight $w_{ij}$ on each counted
door in its direction and zero elsewhere. Set $h=Gf$ with
$f_i=\sum_j w_{ij}$ and $h_{40}=0$. At any prefix of legal payments,
let $g_i$ be the opening grant and $\ell_i$ the current surplus.
The cumulative reading is

$$
\sum_i h_i(g_i-\ell_i)+\sum_{ij}(w_{ij}-h_i+h_j)n_{ij}
$$

where $n_{ij}$ counts payments. This follows by collecting incoming
and outgoing terms. Each triple of residual weights sums to zero.
A cyclic hand leaves at most two terms of that triple, so the largest
absolute residual at each register bounds its contribution.
The [exact rational checks](test_dose.py) give the following bounds
in opening units.

| Reading | $h_0=h_2$ | $h_{36}$ | Maximum error at closure |
| --- | ---: | ---: | ---: |
| $A$ | 1 | 0.69 | 60083/4000 |
| $R$ | 1 | 0.69 | 80519/4000 |

The target is $\sum_i h_i g_i$. At closure all surplus vanishes.
Both potentials are nonnegative. Hence the same upper bound holds at
every prefix. Since $B$ includes the final $R$, it inherits both
bounds at closure.

## 2b · Testing agreement before closure

Compare by direction and ordinal on the common contact, checking its
entire order. These markers contribute zero to both instruments.
Write $m,n$ for payments from 28 to 31 and back. Put
$e_{28}=D_{28}-2m$, $e_{31}=D_{31}-2n$. Both have magnitude at most
two by cyclic service. When neither register receives a grant, local
conservation gives

$$
A-R=1.38\ell_{28}+5.64\ell_{31}+2.13(e_{28}-e_{31}).
$$

The two registers receive at most three units between visits and each
can pay three, so each surplus stays between zero and three.
Thus $-8.52\le A-R\le29.58$. The same bounds hold for $A-B$.
For the lower bound apply the inequality at the prefix where $R$
attained its maximum and use that $A$ only increases. For the upper
bound use $B\ge R$. The observers need no scheduler reading.

### Measurements

The [integer counts](counts.jsonl) cover both openings in each row.
The last column pools all contact comparisons over the two runs.

| Grants at 0, 2, 36 | Final $A$ | Final $B$ | Range of $A-B$ including zero |
| --- | --- | --- | --- |
| 64800, 0, 0 | 64800 | 64800 | −6.39 to 5.64 |
| 0, 64800, 0 | 64800 | 64800 | −6.39 to 7.77 |
| 32400, 32400, 0 | 64800 | 64800 | −6.39 to 9.15 |
| 12347, 54321, 0 | 66666.84 / 66671.10 | 66671.10 / 66673.23 | −6.39 to 9.15 |
| 557, 19003, 0 | 19562.76 / 19563.51 | 19569.15 / 19561.38 | −6.39 to 7.77 |
| 0, 0, 20000 | 13798.38 / 13800.51 | 13800.51 / 13798.38 | −6.39 to 7.14 |

Using outside credits alone at the rates calibrated on source 0 gives
differences over 16,000 units on source 2. That control compares
$64800C_{28}/30000$ to $64800C_{31}/34800$.
The instrument at 31 can pause while its signed reading catches up.
Two rising readings do not time the flight between them.

## 2a · Recovering a third source

After observing the displaced control we kept the two payer counts
separate. Write $C_j$ for receipts from $j$. Requiring zero response
to 0 and 2 and unit response to 36 gives

$$
X_{28}=7.5D-13C_{15}+2C_{35},\qquad X_{31}=-D+3C_{36}.
$$

Add $0.31X$ locally to the **signed** readings. The three response rows
now have determinants $1/972$ and $-5/972$ in the order $D$, lower payer,
higher payer. The same residual proof gives absolute errors below 40 and
6 for $X$, and 18 and 21 for the corrected totals, on any mixture of
these three sources. These are endpoint tests.

| Total | From 36 | Opening | $X_{28}$ | $X_{31}$ | Corrected 28 | Corrected 31 |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 5853 | 3449 | 1541 | 3441 | 3450 | 5852.85 | 5862.03 |
| 5853 | 3449 | 1542 | 3456 | 3449 | 5857.50 | 5857.46 |
| 29701 | 6301 | 1541 | 6302 | 6301 | 29700.50 | 29702.32 |
| 29701 | 6301 | 1542 | 6306 | 6301 | 29706.00 | 29702.32 |

The [fresh comparisons](mixtures.jsonl) distinguish two failures.
With 20,000 at 15 the estimates differ by over 20,000 on each opening.
With 64,800 at 37 both recover 30,780. A release of 30,780 at 0 gives
the very same counts at each external door of both readers. The response
row for 37 is 19/40 of that for 0. On each opening the 37 and 0
releases give identical outside counts. Ordered payment words distinguish them, as does a
third register. Register 30 receives 63,540 credits in the first case
and 22,230 in the second.

## 2b · Letting the sources vary freely

The [six-reader result](PANELS.md) gives three disjoint groups. For
each boundary payer the other two groups see one of its alternate
payments. Pairing by ordinal in that payer's cycle limits the count
difference to one at any prefix. Adding six counts at closure gives a
uniform bound without a shared clock.

The [tests](panels.jsonl) give 19,285 on direct losses when every
register $i$ receives $(i+1)^2+7$. The other two groups give 19,287
and 19,288 on 1541 and 19,286 and 19,287 on 1542.

* Without the added background, the 19,440 and 12,960 comparisons
  agree on every door total at all 35 outside readers. All 35 ordered
  opcode sequences differ in each of the twelve pairs.
* With the [specified background](PLAN.md) the two totals are 6,291 and
  6,034. All 35 ordered byte sequences agree in each of twelve pairs,
  including the five label bits. No pooling of these journals can recover
  the difference. The test excludes auxiliary pages and stamps.

## Replay

From [this commit](https://github.com/muellerberndt/large-defect-collider/tree/87b8d947ec9a925f1cfc03938951d7f7b4cc3b9a)
put docs/kernel/level-indexed/kernel.js, docs/kernel/level-indexed/inputs.json
and docs/player/level-clocks-data.js side by side in OPH_LEVEL_REPLAY.
The loader checks each SHA-256 before use. From the OPH root run

~~~sh
export OPH_LEVEL_REPLAY
python -B -m pytest -q -W error model/evaluation/level_indexed
~~~

Without those files the arithmetic and saved count checks still run.
With them the tests reproduce the five sets of results below.
The [clock replay](clocks/README.md#replay) lists the additional archives.

* [Initial comparison](read.mjs) records the opening, grants, final D,
  C, signed and maximum readings in hundredths, directional match counts,
  gap extrema and maximum absolute credit difference in units of 54/725.
  The digest covers one JSON array per match with a trailing LF.
* [Third source](mixtures.mjs) records both exterior debit counts by
  side, both receipt counts by payer, the digest of each outside word
  and register 30's total credits.
* [Reader groups](panels.mjs) records each group sum, a digest of counts
  and opcode hashes, the number of differing outside words, and for
  buffered pairs the differing label locations and digests of the
  length-delimited outside books.
* [The chart reader](charts.mjs) verifies ordinary releases and records the
  disjoint rows, the covering panel and the local counts.
* [The survey](survey.py) calibrates from first receipts, checks every
  predicted payment sequence and repeats with reversed priority.
