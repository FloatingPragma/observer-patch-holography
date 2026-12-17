# Four ways to find positive charges together

**OW-13 · 2a.** At count 128 the deliberately split starts pass all
four tests together more often than either line. Even on arbitrary
inputs the [registered interaction](../../SPEC.md#release-and-detection)
forces at least one of the four patterns with probability above
**.14636** at a fair choice of immediately before or after C.

[Replay](triple_check.py) · [Rates in billionths](triple_check.json) ·
[Checks](test_triple_check.py)

## Compare one terminal reading per copy

**2b.** Use the [ten World homes](../baryons/GUIDE.md), Level 202
job 20261216-v5-r13952-02, shot zero. The receipt pins the manifest,
registration and line inputs. Seven receivers register the openings.
The follow-ups supply the [outward N and P lines](OUTWARD.md)
and [split launches](RANK_MEETING.md#an-early-check-against-disabled-exchanges)
with positive triples on 012 and 678. Start the companion at 9.
Retain two singles of each letter, cumulative electric links, blank
exterior and a common primary tape. Hold faces and the shortcut.
Release all nine links, counting matched writes including waits
from activation. Repeat A (6,2), B (7,1,5), C (4,8,0), D (3) by
left seat. No intermediate question is asked.

Order the six terminal positive charge reports by seat. **Any**
requires three adjacent positives somewhere. **First** requires
ranks 1–3 adjacent. **Fours** fits ranks 1–3 and 4–6 each inside
four consecutive seats. **Pairs** allows at most one intervening
seat for each of 12, 34 and 56 simultaneously. **All** requires
every test on that same reading. Average over a uniform choice
of completed count 1–128 independent of outcomes.

| Launch | Any | First | Fours | Pairs | All | All at 128 |
|---|---:|---:|---:|---:|---:|---:|
| N line | .5994 | .2037 | .3019 | .6743 | .0533 | .0450 |
| N split | .8090 | .3758 | .3989 | .6082 | .1224 | .1296 |
| P line | .5844 | .2059 | .2961 | .6486 | .0411 | .0388 |
| P split | .8062 | .3984 | .4016 | .6123 | .1281 | .1264 |

Both split starts give First with certainty at launch and .500239
after A. Only exchange 2 can spoil it, changing the cut from 3 to
−1. At 128 even absolute errors of .03 per All rate preserve the
split advantage. These are calculated probabilities. A split launch
is a preparation control, without a certificate of unbound energy.
Present ranks establish neither lasting constituent identity nor
physical distance.

## A sharp bound for the union

**1 → 2a.** Of the 210 positive seat sets, only six miss all four
tests. Every miss has positives at 0 and 9 and a weak single at
1 or 8. At C the positive counts on 01 and 89 are separately
preserved. In each such block with misses choose the left endpoint
if 01 has one positive, the right otherwise. A miss on both sides
of C requires that endpoint to stay positive. The other two turns
preserve this question and commute with the chosen turn because
only the exchanged cut changes.

The chosen end cut is $q_0$ or $-q_9$ in thirds. Its square changes
from 1 to 0 or 9 on a hop. For $j=1,8$ the [hop rate](OUTWARD.md#the-two-visits-establish)
is $h_j=(g\sin r_j/r_j)^2$, $g=\pi/4$ and
$r_j^2=g^2+(j/216)^2$. Sinc decreases here, so every stay amplitude
has modulus at most $a=\sqrt{1-h_8}$. Distinct retained words remain
orthogonal. With miss projector $M$ and C gate $U$ this proves
$\|MUM\|\le a$ even under interference. The two miss projectors
$M,U^\dagger M U$ therefore sum to at most $(1+a)I$ by their
two-block Gram matrix. The mean union probability is at least
$(1-a)/2=.14636227\ldots$ for any input, including mixtures.
This bound concerns the union, with no guarantee on each pattern.

**Sharpness and failure control.** Separately prepare the layout
$++4++5+45+$ just before C with the same two alternating colour
triples in positive rank order. Call its unit vector $v$. Either
outcome on 4 still misses unless 9 transfers to 8. The union
probability changes from zero to $h_8=.499761\ldots$. Withholding
exchange 8 alone while retaining all electric waits leaves zero.
Since $\|M U v\|=a$, the normalized input proportional to
$v+U^\dagger M U v/a$ attains the bound. This last input is an
algebraic witness in the allowed sector. The [tests](test_triple_check.py)
check both ends explicitly. No branch is selected during a release.

## A separate fifth question with a movable spare

Call the charge event $H$ if three disjoint consecutive groups of three
seats each report two positives and one weak. The remaining seat must
be weak at 0, 3, 6 or 9. Count each trial once. Of 210 positive seat
sets, 60, 16, 4 and 1 admit respectively one, two, three and four
divisions. All valid divisions pair the same positive ranks 12, 34,
56. Read ordinary colours too. Score $T$ for $H$ and a matched colour
in each pair. The three repeated names must be distinct. This question
leaves the four-event union and intersection above unchanged.

| Launch | $H$ at 8 | $T$ at 8 | Mean $H$ at 1–128 | Mean $T$ at 1–128 |
|---|---:|---:|---:|---:|
| N line | .54270 | .15399 | .55361 | .13759 |
| N split | .56876 | 0 | .35816 | .00970 |
| P line | .62253 | .17894 | .54620 | .12787 |
| P split | .57861 | 0 | .36464 | .01124 |

At count 2 on the split starts $H$ needs a hop at 2 and one at 5.
Otherwise 012 or 678 remains all positive and the only possible
spares fail. Their squared cut changes are $-8$ and $1-q_5^2$ with
$q_5$ the charge initially at seat 5. Thus the rates are $h_8^2$
on N and $h_8 h_1$ on P. Making 5 wait once gives zero on both.
At count 8 the split N even beats its line on $H$, yet misses $T$.

The [colour embedding](embedding.py) sums over ordinary names at
each layout. On the signed span, [the colour bound](COLOUR_GUARD.md#why-two-settings-suffice)
applies separately to every successful layout, also with seat 9
released. The matched effect is one third of a rank-one projector
whose expectation on products across any division is at most half.
Thus $6T-H$ in mean is at most zero on such mixtures and at most
one in general. On the uniform count lottery, **over .2719 N and
.2210 P** of all attempts must therefore belong to qualifying
components entangled across every division in any pure colour
decomposition after resolving layout. Errors of .01 in each rate
can reduce these lower bounds by at most .07. This uses the signed
preparations and their invariant evolution. Ordinary readings alone
cannot certify that premise for unknown launches. It establishes
correlations at the chosen stops, leaving entangled escape open.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v5.openwave.row_13
.venv/bin/python -B -m "$p.triple_check"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_triple_check"
~~~
