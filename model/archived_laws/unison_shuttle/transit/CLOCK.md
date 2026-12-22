# Can a change of clocks explain all the arrival labels?

**No choice of increasing clocks fits fixed directed travel
times on these five stations if each route first becomes
available at the first direct light arrival.** All four
histories have a contradiction starting on home 0's clock.
Allowing one additional receiving write leaves one directed
contradiction on 818010, with 0 among the intermediate homes.
This tests a physical interpretation of the recorded order.
The experiment sent no light pulses.

[Plan](CLOCK_PLAN.md) · [Calculation](timing.py)
· [Counts and first witnesses](timing.json)
· [Independent replay](audit_timing.py)
· [Controls](test_timing.py) · [Finite inequalities](Flight.lean)

## 1 · Which records supply the comparisons?

Take the first 500 active closes on each of four complete
neutral L3 Shuttle settlements. Home 0 reads the survey at
its seal. Receiver 1279 independently verifies the same
comparisons. Each origin counts $\pi/(6\log 3)$ per active
write on the local reference clock. Use only the ordering
of these labels at each home. The five stations are 0,
654, 572, 1204 and 1019, retained from the
[separate range test](RANGES.md).

Keep the [contact and corner interpretation](ORDER.md).
Follow the actual three appointments at each home in
their recorded order. Both outputs of a meeting may
depend on both inputs. Also permit one parallel connection
from the previous close of each home to the next close
of every home sharing a corner. It cannot be relayed again
within that write. Write $F_{ij}(n)$ for the earliest close
of $j$ thus reachable from close $n$ of $i$. Include waiting
along each local journal. The number 501 marks no threshold
in the window and cannot serve as a measured arrival.
The first calculation propagates latest contributing labels
forward. The second propagates earliest receiving labels
backwards. Their 12,500 entries per settlement agree by
digest, including the diagonal and unavailable entries.

## 2a · What the clocks are allowed to do

Let $T_i(n)$ be any strictly increasing optical time for
each origin. No equal increments, common start or independent
offset calibration are assumed. The hypothesis is a fixed
delay $d_{ij}$ for each ordered pair in these units. It
includes fixed comoving stations in a single optical metric
when all scale and clock changes can be absorbed into these
functions. No Euclidean distance or dimension enters.

Suppose the recorded threshold is at the first direct
arrival or up to $s$ receiving writes later. At
$m=F_{ij}(n)$ the hit implies

$$
 T_j(m)-T_i(n)\ge d_{ij}.
$$

At $r=F_{ij}(n)-1-s$ the miss implies

$$
 T_j(r)-T_i(n)<d_{ij}.
$$

The strict inequality assumes a pulse on the light cone
would count as arriving. The absence of a path gives this
upper bound only under the specified physical assumption.
Use $s=0$ and $s=1$. Each next comparison starts at the
label actually chosen in the preceding inequality.

## 2b · Compare two sums with the same endpoints

Start at one close of $i$. Add the four hit inequalities on
$i,j,i,k,i$. Separately add the four miss inequalities on
$i,k,i,j,i$. A miss is a scalar comparison. No message
traverses the missing paths. The intermediate times cancel
within each sum. Both sums use each directed delay once.
If $h$ and $m$ are the final labels, this gives

$$
 T_i(m)-T_i(n)
 < d_{ij}+d_{ji}+d_{ik}+d_{ki}
 \le T_i(h)-T_i(n).
$$

Consequently $m<h$. If delays are reciprocal, the
three-leg comparison of hits on $i,j,k,i$ and misses
on $i,k,j,i$ gives the same strict label ordering.
[Shuttle.Flight.directed and reciprocal](Flight.lean) check
these implications. Only the final station's monotonicity
is needed for the last step.

On **818010** take the following events, written as
(home, local label). In each pair of rows, one clock
interval would have to be both at least and strictly less
than the sum of the same directed delays.

| Extra receiving writes | Comparison | Start | Second | Third | Fourth | End |
|---:|---|---|---|---|---|---|
| 0 | Hits | (0, 48) | (654, 60) | (0, 73) | (572, 80) | (0, 86) |
| 0 | Misses | (0, 48) | (572, 55) | (0, 62) | (654, 74) | (0, 86) |
| 1 | Hits | (1019, 2) | (572, 14) | (1019, 24) | (0, 31) | (1019, 39) |
| 1 | Misses | (1019, 2) | (0, 8) | (1019, 15) | (572, 27) | (1019, 39) |

[The concrete Lean implications](Flight.lean) use these
labels in `at_zero` and `with_allowance`. The [second
delivery](audit_timing.py) supplies the independent check
of the corresponding graph thresholds. The identification
with physical arrival times is the outstanding hypothesis.

### Counts on all four histories

Take every ordered triple of distinct stations and every
starting close 1 through 400. The required thresholds are
available in all 24,000 comparisons per entry. Each cell
shows **violations / distinct starting closes with a
violation / such starting closes at home 0**. A start
includes its origin. Overlapping witnesses are dependent.

| L3 start | Directed | Directed with one extra write | Reciprocal | Reciprocal with one extra write |
|---|---:|---:|---:|---:|
| 717002 | 76 / 70 / 6 | 0 / 0 / 0 | 1,401 / 1,112 / 75 | 3 / 3 / 0 |
| 818010 | 52 / 44 / 4 | 1 / 1 / 0 | 3,602 / 1,752 / 350 | 24 / 21 / 11 |
| 919006 | 53 / 44 / 15 | 0 / 0 / 0 | 1,648 / 1,186 / 226 | 1 / 1 / 1 |
| 1020040 | 83 / 73 / 14 | 0 / 0 / 0 | 489 / 422 / 103 | 0 / 0 / 0 |

No violation in a column leaves that test undecided. It
does not construct a clock or geometry. The [arithmetic
controls](test_timing.py) retain fixed delays under unequal
irregular clocks, distinguish direction dependence from
reciprocity, and check a temporary delay and unavailable
thresholds. They supply no simulation observations.

### What could vary?

If the delays in the miss comparisons differ by
$\Delta_e$ from the corresponding hit delays, the same
argument yields

$$
 T_i(m)-T_i(h)<\sum_e\Delta_e .
$$

For the three-leg comparison this change can include an
orientation difference. For example the first reciprocal
witness on 919006 starts at home 0's close 6. Hits finish
at 32 and the miss comparisons at 33. At least one of the
three changes must exceed one third of
$T_0(33)-T_0(32)$ in the proposed optical clock
[by the finite bound](Flight.lean). No absolute duration
in physical units follows.

Time-dependent propagation, moving stations, waiting beyond
the stated allowance or unregistered signals can change the
test. The comparison gives no attribution to a specific
cause such as expansion or gravity. An independent return
or a theorem tying these particular paths to the first
physical signals is needed for that interpretation.

~~~sh
p=model.candidate_laws.unison_shuttle.transit
a=../runs/shuttle-L3-717002
b=../runs/shuttle-L3-818010
c=../runs/shuttle-L3-919006
d=../runs/shuttle-L3-1020040
python -m "$p.timing" "$a" "$b" "$c" "$d"
python -m "$p.audit_timing" "$a" "$b" "$c" "$d"
python -m pytest -q model/candidate_laws/unison_shuttle/transit/test_timing.py
(cd Lean && lake env lean ../model/candidate_laws/unison_shuttle/transit/Flight.lean)
~~~
