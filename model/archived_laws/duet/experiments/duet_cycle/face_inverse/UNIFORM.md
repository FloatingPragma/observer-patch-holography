# A uniform optimum for five listeners on a known graph

Each of homes 0 through 4 reports the fraction of neutral launches that
return to its own positive direction. With the allocations below, every
price profile that the preparation of archived Duet Cycle can produce
is the **only** compatible profile whenever it survives the count test.
This is a finite inverse problem on a supplied Level 0 graph with a
supplied detector. The final law remains open.

| Stop | 1 | 2 | 4 | 6 | 9 | 11 |
|---|---:|---:|---:|---:|---:|---:|
| Units per listener | 1 | 8 | 1 | 8 | 13 | 6 |
| Launches | 65,536 | 524,288 | 65,536 | 524,288 | 851,968 | 393,216 |

[Plan](UNIFORM_PLAN.md) · [Certificate](uniform.json) · [Reused streams](uniform_replay.json) · [Primary study](README.md)

[Allowing the first two exposures to vary](#releasing-the-first-two-exposures-under-a-staged-requirement)
reduces the survey to **35,389,440 launches** when the first two stops
must identify the first ten prices on their own.

## 2a · The optimization problem

**Theorem, conditional on the apparatus and arithmetic specified here.**
Fix these six stops and all five listeners. Use the same positive integer
number of 65,536-launch units at a stop for each listener. Fix the first
two entries at 1 and 8. Retain all price vectors in $\{0,1,2\}^{20}$
passing the closed two-sided Clopper–Pearson intervals, one tail
$\alpha=1/57000$. Require that no report can retain a target in the
preparation set together with any distinct public competitor.

The displayed allocation uniquely minimizes both the sum of exposures
and the sum weighted by stop in this class. Thus it minimizes any
nonzero nonnegative linear combination of the two costs. Its cost per
listener is 37 units and 252 stop-weighted units. The lower bound uses
the exact count rule. The upper bound combines sufficient inequalities
with exact checks at five residual ordered pairs.

The proof allows every combinatorial choice in the preparation. For
each of 6,093 four-edge matchings avoiding home 5, assign price one to
5 and every smaller endpoint, two to each larger endpoint, and one to
four distinct homes among the eleven unused homes other than 5.
The other six homes have price zero. Each repaired endpoint has one
unit of writing and one spare before transfer. Sending the smaller
endpoint's spare to its recipient gives the stated prices, independent
of sign, waits and order. The [enumerator](envelope.py) deduplicates
2,010,690 choices to **1,185,251 targets**. The seven lower-bound
witnesses also run through native preparation with legal matching and
recipient choices fixed explicitly. No claim concerns the image of
a particular finite list of pseudorandom seeds.

Every target has total 17. The observer never uses this total or the
preparation set. The guarantee implies separation if both profiles
must be targets. The optimality proof allows competitors outside that
set. Changing the reader to use the preparation constraint changes
the optimization problem. Arbitrary pairs in the full alphabet, unequal
exposures between listeners, different stops, finer units and other
interval rules remain open.

### From spectral observations to integer covering

For any finite family of profiles let $p_c(a)$ be the predicted success
probability of profile $a$ in channel $c$. Here the channels are
listener and stop pairs, with probabilities from the [diagonal return
identity](../READINGS.md).
At each exposure, the [integer acceptance range](HALF.md#integer-acceptance-ranges)
is a closed interval of counts. A report retaining two profiles exists
exactly when the ranges intersect in every channel. One can choose
an integer independently in each intersection. Thus a choice of one
exposure per stop must cover every required pair by at least one
disjoint channel. The graph enters through the probabilities and the
profile set. The covering argument works for other finite binomial
observation models as well.

The [prefix certificate](half.py) applies to every admissible pair at
stops 1 and 2. A shared table forces equality of the first ten prices.
The minimum exponent at stop 1 is 26.7075 and the minimum difference
between disjoint count cuts at stop 2 is 204. There are 2,420 prefixes
among targets. Each has 59,049 possible public suffixes, so the remaining
test covers **69,986,701,048 ordered pairs** after removing self-pairs.

### A sharper sufficient test for one channel

Write $p=\sin^2 a$, $q=\sin^2 b$ with $0<a<b<\pi/2$ and $\delta=b-a$.
Put $\rho=\cos\delta$, $s=\sqrt{pq}/\rho$ and
$\lambda=\log(\tan b/\tan a)$. Write $P_t(j)$ for binomial mass at
$j$ in $N$ trials. The geometric mean of the two masses is
$\rho^N P_s(j)$. Half their log likelihood ratio has slope $\lambda$
in $j$. For any cut $k$, bound $P_s(j)$ by its mode mass $M$ and
sum geometric series away from $k$. The factors from the likelihood
ratio at $k$ cancel in the product, giving

$$
\sqrt{\Pr_p(K\ge k)\Pr_q(K\le k)}
\le \rho^N M/(1-e^{-\lambda}).
$$

A common count requires the left side to be at least $\alpha$.
Assume both absolute amplitudes lie in $[l,0.7]$, and put $v=l^2(1-l^2)$.
Then $p\le s\le q<1/2$ and $s(1-s)\ge v$. A mode $m=\lfloor(N+1)s\rfloor$
satisfies $|m/N-s|\le1/N$. The bounds used here give $Nv>1$, so
the mode is interior. Applying [Robbins' factorial bounds, equations
1–2](https://heuklyd.github.io/papers/pdf/Robbins-1955.pdf) and dropping
the factor $\exp[-N D(m/N\Vert s)]\le1$ gives

$$
M\le \frac{e^{1/(12N)}}{\sqrt{2\pi N s(1-s)(1-1/(Nv))}} .
$$

Indeed $x(1-x)$ is 1-Lipschitz on the unit interval. Also
$1/[(1-e^{-\lambda})\sqrt{s(1-s)}]=\rho e^{\lambda/2}/\sin\delta$,
and $\lambda\le\delta/\sqrt v$ by differentiation.

If $N\delta^2/2>10.951$, the original affinity criterion suffices since
$-\log\cos\delta\ge\delta^2/2$. Otherwise suppose $N\delta^2/2>C$
and $N\ge N_0$. With $h^2=21.902/N_0$, the preceding bound divided
by $\alpha$ is at most

$$
\frac{57000\exp(-C+h/(2\sqrt v)+1/(12N_0))}
{\sqrt{4\pi C(1-1/(N_0v))}\,(1-h^2/6)} .
$$

This uses $\sin\delta\ge\delta(1-\delta^2/6)$. The [Arb check](uniform.py)
rounds up the following bounds. Each is below one and certifies exclusion.

| Stop | Minimum units for this bound | $l$ | $C$ | Upper ratio |
|---|---:|---:|---:|---:|
| 4 | 1 | 0.09 | 8.75 | 0.955 |
| 6 | 3 | 0.10 | 8.68 | 0.979 |
| 9 | 6 | 0.20 | 8.65 | 0.976 |
| 11 | 5 | 0.06 | 8.70 | 0.973 |

### Exhaustive upper bound

[The single-thread scan](scan.cpp) evaluates all 142,898,580 profiles
in the relevant prefix groups. It uses the row-stochastic transpose
and a three-term recurrence with one emitting basis vector at a time.
The binary64 assumptions and [error recurrence](README.md#numerical-safeguards)
of the primary study apply with the three equal off-diagonal terms
grouped before multiplication. The absolute local error is below
$2^{-44}$ for entries below two and four nonzero coefficients.
Through degree 11 the propagated error is below $10^{-8}$.
The scan checks the amplitude limits in the table with $10^{-6}$ of
slack and aborts on violation. Use ordinary binary64 operations without
fast math or contraction.

For $x=|\text{amplitude}|$ truncate the positive series of $\arcsin x$
through degree 11. Its remainder increases with $x$, so differences
of the polynomial underestimate angular differences. Its derivative
is below 1.5 on $[0,0.7]$. The Horner evaluation and scaling by a million
use fewer than 40 rounded operations on positive terms, with relative
error below $40\cdot2^{-53}/(1-40\cdot2^{-53})$. Subtracting two from
the absolute difference of the floored millionths, then clipping at
zero, covers both arithmetic error and truncation to integers.
The integer test uses $N d^2>2C\,10^{12}$ for the resulting gap $d$.

For stops 9 and 11, cumulative bitsets index each listener's values
in buckets of 1,024 millionths. The range queries include both boundary
buckets and a spare unit beyond the threshold. Only suffixes outside a
necessary range can disappear. The direct scan then checks all four
later stops for surviving suffixes. At each stop the largest gap across
listeners suffices. The optional grid search groups pairs by sufficient
unit thresholds and takes suffix maxima over three coordinates to obtain
the fourth requirement. Among units up to 64 and above the tabulated
minima this conservative test gives late counts (1,8,13,7) for both
objectives. A proposal one unit lower at stop 11 leaves five ordered
pairs. The direct count checks resolve all five.

| Prefix | Target suffix | Rival suffix | Stop | Home | Difference between cuts |
|---:|---:|---:|---:|---:|---:|
| 41077 | 12082 | 12106 | 11 | 0 | 11 |
| 41077 | 12106 | 12082 | 11 | 0 | 11 |
| 41080 | 11839 | 11863 | 11 | 2 | 7 |
| 41080 | 11863 | 11839 | 11 | 2 | 7 |
| 41080 | 11865 | 11889 | 9 | 3 | 10 |

Each code uses ten base-three digits, least significant first, in
native home order. For the last pair the stop 11 ranges at home 2
overlap. At stop 9 home 3 they are 110,024–112,598 and 112,608–115,208.

### Why every competing budget fails

For a fixed pair and a channel define
$S_N=\sum_k\min(P_p(k),P_q(k))$. This is the least sum of type I and
type II errors for testing the two simple hypotheses. At each count,
choose the hypothesis with larger mass. The likelihood ratio of the
full sequence depends only on the count, so this is also optimal
given the sequence. More draws cannot increase $S_N$ because a test
can ignore them.

If the accepted count ranges are disjoint, monotonicity of the binomial
laws in the success probability orders the ranges. A threshold between
them has both errors strictly below $\alpha$. Consequently $S_N\ge
2\alpha$ proves an intersection at **every** smaller positive exposure.
This argument avoids assuming discrete quantiles vary smoothly with
sample size.

[The lower-bound verifier](obstruction.py) first tries
$S_N\ge \rho^{2N}/2$ by Cauchy–Schwarz applied to the square roots of
the pointwise minimum and maximum masses. Their sums are $S_N$ and
$2-S_N$. Otherwise it certifies the log likelihood crossing and sums
the two tails with Arb. The following limits are in units at stops
4, 6, 9, 11 respectively. Each row gives one pair with $S_N>2\alpha$
at every listed limit and listener. The first ten prices coincide.

| Prefix | Target suffix | Rival suffix | Componentwise upper limits |
|---:|---:|---:|---|
| 3189 | 57466 | 57361 | 52, 35, 11, 11 |
| 52093 | 3222 | 3951 | 27, 7, 25, 23 |
| 14128 | 1825 | 1717 | 17, 18, 19, 4 |
| 8356 | 18013 | 18048 | 11, 15, 7, 17 |
| 16396 | 11431 | 11539 | 6, 11, 14, 5 |
| 6160 | 14449 | 14865 | 2, 8, 2, 25 |
| 4705 | 23026 | 23049 | 3, 9, 12, 7 |

Every allocation bounded componentwise by one row fails because a
common count can be chosen in every channel. For positive integers
$a,b,c$ at stops 4, 6, 9 the largest admissible last coordinate in
the union of the two cost sublevel sets is

$$
\max\left(28-a-b-c,\left\lfloor(235-4a-6b-9c)/11\right\rfloor\right).
$$

Checking $a,b,c$ from 1 to 58 covers every possibility. The seven
rows exclude **42,679 allocations** and leave exactly (1,8,13,6).
Thus the finite scan cap in the exploratory search adds no restriction
to the optimality theorem. This lower-bound method also applies to
other finite designs with nested samples and a scalar binomial count.

## 2b · Opening 7 and retrospective comparison

The supplied exploratory script and [independent reconstruction](uniform.py)
agree on opening 7. At (1,8,7,8,9,8) its constructed table retains
two profiles with totals 17 and 16. The probability of retaining the
pair at the target is about $3.0651\times10^{-21}$ under independent
binomial series. A total of 16 is impossible under the stated preparation.
The public alphabet permits it. The proposed (1,8,6,8,10,8) separates
that pair at stop 9 home 3 with a cut difference of 23. The supplied
script excludes all 472,384 suffix rivals of the eight selected targets.

The first row of the lower-bound table defeats that proposal. Its native
opening uses explicitly selected legal choices. Its rival changes homes
11, 13 and 14 by +1, −1 and −1. The constructed counts retain exactly
these two profiles, with joint retention probability about
$1.074\times10^{-22}$ under the same independence assumption. Both
tables are mathematical examples. These tiny probabilities concern only
the indicated pairs and say little about loss of the target itself.

| Design, units in stop order | Launches | Exchanges | Correct prices on reused streams |
|---|---:|---:|---:|
| Proposal, 1 8 6 8 10 8 | 40,304,640 | 262,471,680 | 60/60 |
| Uniform optimum, 1 8 1 8 13 6 | 36,372,480 | 247,726,080 | 60/60 |

Costs sum over three openings and five listeners and exclude unchanged
confirmations. The [prefix replay](uniform_replay.json) verifies all
source streams against the original receipt. Both allocations keep
one profile per opening and reproduce every [sealed forecast](sealed.json).
The 195 confirmations are historical. The optimum uses 32.05 times
fewer neutral launches than the four-stop historical schedule.

The simultaneous 99% retention statement applies pointwise to a fixed
design with independent trials within each channel and the prescribed
probabilities. The uniform result quantifies over targets and count
tables conditional on retention. It does not assert 99% simultaneous
success across all possible experiments, nor independent prospective
validation after design exploration. The graph and rate rule remain
supplied. No physical ranges, active-law change or OpenWave result follows.

## Releasing the first two exposures under a staged requirement

This extension was selected after the fixed-prefix search. Keep the
same cost grid and count rule, allow all six positive exposures to vary,
and require that a surviving target's first ten prices are uniquely
identified by stops 1 and 2 alone. This is a stronger requirement than
recovering them after all six stops. The [staged verifier](staged.py)
and [receipt](staged.json) give the unique optimum for this class.

| Stop | 1 | 2 | 4 | 6 | 9 | 11 |
|---|---:|---:|---:|---:|---:|---:|
| Units | 1 | 7 | 1 | 8 | 13 | 6 |
| Launches | 65,536 | 458,752 | 65,536 | 524,288 | 851,968 | 393,216 |

One unit at stop 1 is sufficient by the original argument. At stop 2
the minimum cut difference over all 81 comparisons at seven units
is 41 counts. The remaining four stops use exactly the same uniform
certificate.

For necessity take the two native choices coded (4698,57955) and
(2511,58684). Among homes 0 through 9 they differ only at home 7.
All stop 1 readings coincide. At stop 2 only listener 4 sees the
difference. With six units its two count ranges are 66,101–68,053
and 64,229–66,159. The certified ratio $S_N/(2\alpha)>1.70$ for that
channel rules out all six or fewer units. Extra questions at stop 1
cannot help. The seven suffix obstructions have equal first ten
prices on each pair, so they apply at any early exposures. Combining
these bounds proves the two cost minima and uniqueness.

The replay uses 35,389,440 launches and 245,760,000 exchanges over the
three openings, for a launch reduction factor of 32.94 against the
historical schedule. It recovers all 60 prices and reproduces the sealed
predictions. Run `python -B -m model.archived_laws.duet.experiments.duet_cycle.face_inverse.staged`
for the early certificate, appending the original run directory for
the descriptive replay.

If later readings may resolve an ambiguous prefix, the two early
stops require at least one unit each by convention. The suffix lower
bound therefore gives at least 30 units per listener and 238
stop-weighted units. The corresponding upper bounds are 36 and 250.
Closing these gaps requires handling competitors that differ before
home 10.

## Reproduction

Use CPython 3.12 and the pinned dependencies from the [primary
study](README.md#offline-replay). The commands below run on one CPU
thread from the repository root with a C++17 compiler. Use a fresh
external working directory. The scanner checks each emitter in blocks
of 64 suffixes and keeps one prefix group in memory.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
D=model/archived_laws/duet/experiments/duet_cycle/face_inverse
M=model.archived_laws.duet.experiments.duet_cycle.face_inverse
WORK=$(mktemp -d "$HOME/duet-scan.XXXXXXXX")
export TMPDIR="$WORK" DUET_SCAN="$WORK/scan"
g++ -std=c++17 -O3 -march=native -ffp-contract=off -Wall -Wextra -Werror "$D/scan.cpp" -o "$DUET_SCAN"
python -B -m "$M.uniform" --scan "$DUET_SCAN" --search > "$WORK/uniform.json"
python -B -m pytest -q -W error -o consider_namespace_packages=true model/archived_laws/duet/experiments/duet_cycle
~~~

Omitting `--search` checks the optimum directly and skips the exploratory
grid summary. Compare parsed JSON. The tests compare the accelerated
filter on the five remaining targets against dense NumPy enumeration
without bitsets when `DUET_SCAN` is set. To repeat the optional
descriptive check with the original neutral files in `$OUT/run`, use

~~~sh
python -B -m "$M.uniform" --replay "$OUT/run" > "$WORK/uniform_replay.json"
~~~
