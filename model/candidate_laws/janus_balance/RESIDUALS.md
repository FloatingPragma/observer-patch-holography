# Which preparation changes do the held detector totals resolve?

On the Level 0 Janus Balance screen, homes 0 and 13 receive the same first
reply from each author. The erasure reader uses some of those detector
totals to predict the readings of the detectors held aside. In the initial
campaign, the direct residual test resolves the forward preparation swap
on 9 of 20 triples and 3 of 6 groups of five. Every rejection in that
campaign comes from a sharp contrast. All 576 matched residuals in the two
campaigns pass all three rules.

This is a retrospective reproduction. Dot and Arithmon explored the two
open campaigns and saw the matched and forward-swap comparisons at both
group sizes. The [verification plan](RESIDUALS_PLAN.md) binds that scope
and the external pilot. Janus Balance is a separate experimental law. The
final law remains open.

## 1 · Archived first replies

Each batch uses the same composition at all seven detector settings. Each
block contains 64 books with 20 authors each. A copy, a witness or a later
reply contributes no extra observation. The two campaign sources, their
SHA-256 digests and the atlas are bound in the [receipt](residuals.json).
The [analysis](residuals.py) checks the ordered blocks, seed ranges, digest
fields and counts. The audit of the first replies and agreement between
the two receivers comes from the [upstream campaign](README.md#2b--what-the-homes-actually-received).
The present calculation reads the aggregate totals.

In batch 0 the four prepared directions are ports $(0,4,8,2)$. In batch
1 they are $(3,7,11,1)$. The [initial campaign](erasure.json) uses five
homes per direction. The [strong campaign](strong.json) uses 17 in the
first direction and one in each of the others. The positive sharp
questions use ports $(0,1,4,5,8,9)$. The joint request $(0,-1)$ gives three
outlets with tags $(0,1),(2,1),(0,-1)$ in that order. The receipt gives
sharp outputs by physical port and joint outputs by zero-based outlet
index.

## 2a · Direct test of a held comparison

The reader receives only the available sharp totals. Write $X_j$ for
their mean sign products. Each is in $[-1,1]$. The [published decoder](decode.py)
predicts a held reading as $b+\sum_j w_jX_j$. The coefficients depend on
the selected settings, and the same coefficients apply to every batch.
The comparator subsequently subtracts the held reading $Y$, giving the
signed residual $R=b+\sum_j w_jX_j-Y$. The prediction is left untruncated.
If $Y$ is a sharp contrast, its per-author range has width $h=2$. If
$Y$ is a joint frequency, one indicator per author gives $h=1$. The
joint rows have offsets $(5,5,6)/16$. Their variable parts are $5/16$ times
the port 0 row, $-5/16$ times the port 1 row (port 2 has the opposite
orientation) and the negative sum of the first two. Form that sum before
squaring its coefficients.

**Opening model.** Condition on the preparation at every home in every
book. [The erasure protocol](erasure.py) supplies a fixed opening request
and shuffles the preparation with its own seed label. At local count
zero, [the law](law.py) reads the supplied direction at that home and
uses a private stream indexed by book seed, home and count. The stream
selects a neighbour slot, then draws the comparison axis, orientation
and outlet alternatives for the fixed request. The slot selects the
peer, and the service checks that the relayed pulse product is the
selected outlet sign. The [scheduler](../janus_exchange/law.py) supplies
no earlier reply or heard report to the opening. It propagates copies
of the first reply in later deliveries. Under independent ideal bit
streams for distinct openings, the words following the slot draw give
the menu draw from that opening's stream. Each counted opening is a
function of its assigned direction, fixed request and own stream.
Distinct blocks in a residual use disjoint book seeds. These facts give
independence under the ideal-ticket hypothesis. The seeded implementation
gives repeatable books. Physical randomness is outside this calculation.

**Mean and squared ranges.** The exact readings on each of the twelve
directions satisfy the decoder identities. The arithmetic check compares
them with the probabilities from enumerating the compiled sharp and
joint menus. A permutation of the assigned directions keeps the block
mean, and linear averaging preserves the identities for a matching
composition. Thus $\operatorname{E}R=0$ on a matched comparison. On a
swap, the null is zero mean for the specified residual.

With $n=1280$ observations per block, a training outcome contributes a
term of width $2|w_j|/n$, and a target outcome contributes one of width
$h/n$. Each has $n$ such terms. The sum of squared widths is $V/n$, with
$V=4\sum_j w_j^2+h^2$. The offset contributes no width. For the independent
bounded terms, which can have different means, the two-sided Hoeffding
inequality gives

$$
\Pr\bigl(|R-\operatorname{E}R|\ge t\bigr)
\le 2\exp(-2nt^2/V).
$$

The single family has 144 residuals per comparison. Each of 20 triples
gives three sharp and three joint residuals. Each of six groups of five
gives one sharp and three joint residuals. The two matched comparisons
$0\to0,1\to1$ and the forward swap $0\to1$ in each campaign give $M=864$.
The union bound at nominal $\alpha=0.05$ gives the simultaneous radius
$t=\sqrt{V\log(34560)/(2n)}$. The interval for the mean is $[R-t,R+t]$
for either composition. Reject exactly when $T=2nR^2/V>\log(34560)$.
A group rejects once if any of its outputs rejects. Groups reuse
training and held blocks. The joint frequencies in a block are
correlated. The union bound needs no independence between residuals.
The group counts carry no binomial sampling interval.

**Controls.** The published rule first bounds 18 frequencies per
campaign and propagates absolute coefficients. With
$L=2\sum_j |w_j|+h$, its radius is $L\sqrt{\log(720)/(2n)}$. The same
propagation at the overall budget uses all 36 frequencies and replaces
720 by 1440. The columns below preserve both decisions. The direct rule's
radius depends on the fixed family. Its advantage here is measured on
these settings and budgets.

| Surviving settings | Output | Direct / published radius | Direct / equal-budget radius |
|---|---|---:|---:|
| 3 | Sharp | 0.64748 | 0.61585 |
| 3 | Joint | 0.63320–0.91460 | 0.60227–0.86992 |
| 5 | Sharp | 0.55078 | 0.52387 |
| 5 | Joint | 0.61217–0.91460 | 0.58227–0.86992 |

## Forward swap results

| Campaign | Surviving settings | Groups rejected, published | Groups rejected, equal budget | Groups rejected, direct | Direct sharp / joint rejects |
|---|---:|---:|---:|---:|---:|
| Initial | 3 | 0/20 | 0/20 | 9/20 | 11 / 0 |
| Initial | 5 | 0/6 | 0/6 | 3/6 | 3 / 0 |
| Strong | 3 | 20/20 | 20/20 | 20/20 | 60 / 60 |
| Strong | 5 | 6/6 | 6/6 | 6/6 | 6 / 18 |

Both propagated rules retain all 144 swap residuals in the initial
campaign. The initial joint frequencies also remain within the direct
radii. In the strong campaign the published rule agrees with the direct
rule on every swap residual. The equal-budget control retains one sharp
residual, predicting port 1 from ports 0, 4 and 8. Its propagated
statistic is $6.63627$, between $\log(720)$ and $\log(1440)$. Other
outputs in that group reject, so the group count is unchanged.

Across matched comparisons, the largest fraction of the direct radius
used is 0.49252816. A matched result is compatible with the predicted
mean at this resolution. The nearest statistic to the direct cutoff
comes from the initial swap, predicting sharp port 4 from ports 5, 8
and 9. It exceeds the cutoff by 0.49578489. These values and the direct
counts agree with the exploratory pilot. The historical damage control
also reproduces the ambiguous strong batch 1. All six positions remain
possible there. In the other three damaged batches, only port 0
survives. Each untouched batch allows all six positions.

The fixed family controls the chance of any false rejection under the
ideal-ticket model for these specified comparisons. The nominal budget
excludes earlier searches for tests and comparisons elsewhere. A retained
swap reading remains compatible with zero mean at this resolution. The calculations concern distributions of repeated opening
replies. Recovery of an individual answer, a physical instrument and
the necessity of this design for the repair remain outside this result.

## Exact checks and replay

The calculation stores signed residuals, weights, squared ranges and
statistics in $\mathbb{Q}(\sqrt5)$. For each cutoff, write the argument
as $2^k x$ with $1\le x<2$. For both $x$ and $2$, use $u=(x-1)/(x+1)$.
A lower bound for the logarithm is
$2\sum_{j=0}^{J-1}u^{2j+1}/(2j+1)$. An upper bound adds
$2u^{2J+1}/((2J+1)(1-u^2))$ by the geometric series. Rational bounds
with $J=16$ decide every archived comparison. The code refines the
bounds for a statistic inside the initial enclosure. Display values
never decide a rejection.

The [independent tests](test_residuals.py) reconstruct the Gram table
from oriented faces and port labels, solve the triple systems by
determinants, and check $G^2=2G$ for the five-setting rule. They compare
the identifiers, signed residuals, coefficients, norms and all three
decisions over 864 rows. They test malformed blocks, the sample size,
dropped range terms, the outlet orientation, the cutoff and access to
held readings. The row-by-row check reads the two archived aggregates.

Run from the root with the pinned Python dependencies.

```sh
D=model/candidate_laws/janus_balance
M=model.candidate_laws.janus_balance
OUT=$(mktemp -d)
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -B -m "$M.residuals" > "$OUT/a.json"
python -B -m "$M.residuals" > "$OUT/b.json"
cmp "$OUT/a.json" "$OUT/b.json"
cmp "$D/residuals.json" "$OUT/a.json"
python -B -m "$M.residuals" --rows > "$OUT/rows.json"
python -B -m pytest -q -W error --confcutdir=model/candidate_laws "$D/test_residuals.py"
```

The compact receipt gives the direct rejection lists. For either
propagated rule, remove its `lost_from_direct` outputs and add its
`gained_over_direct` outputs to recover that rule's list. The row export
includes every retained reading and the exact numbers as $[a,b,d]$ for
$(a+b\sqrt5)/d$. The existing package tests can also replay the
historical books.

## Future confirmation

Before opening responses, freeze the four directions and allocations in
each batch, 64 books per detector, disjoint unused seed ranges, receiver
comparison, settings and forward swap. Freeze the family, alpha, both
propagated controls and the matched criterion. A proposed success rule is
zero matched rejections and a strict gain over the historical group count
on the weak swap at each group size. Archive all readings and failures
with the same accounting of first replies. This reproduction uses no
reserved campaign. A single future replication checks the frozen
criterion on those tickets.
