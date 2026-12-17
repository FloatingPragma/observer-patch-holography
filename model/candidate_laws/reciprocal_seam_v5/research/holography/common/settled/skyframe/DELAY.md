# Two distinct receipts on a continuing clock

[Plan](DELAY_PLAN.md) · [Experiment](delay.py) · [Receipt](delay.json) · [Checks](test_delay.py)

**2a · What D records.** In a controlled comparison, the start and stop
receipts on D's own clock have mean separation proportional to
$1+2\operatorname{atanh}r$. The sign aperture independently measures $r$.
One retained random priority suffices. Opening no further competition
gives $1+2r$ on the same apertures and clock.

Use the [registered six homes](README.md), v5 Level 202 job
20261216-v5-r13952-02, shot 0, seed 2026120202,
[manifest](../../../../../cloud/receipts/level202-r13952/manifest.json)
SHA-256 e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a.
The delays are simulated follow-ups on the one-neutral opening.
D is 1600534782, B 1600534777, A 1600534730, C 1600534731.
Use a fixed receiver and change the aperture. The independent
[bright +Z banks](result.json) keep every substitute and exclude only
the BD blanks. The measured Z mean equals the probability of an A
return on the bright signal, since a failed opening gives a fair
substitute. This test uses the AC opportunity on every service.

1. The first trigger arrives at D. Send the neutral to A by the inverse
   transfer. Make the axial comparison. The only terminal positions are
   A, H and J. A counts as a pass. Restore A from the sharp result.
   Send continue from A or stop from C through the fixed transfer. D
   sees occupied or vacant respectively. B and D restore D on a stop.
2. On a pass grant a pair of comparisons. Always complete both,
   including the second after a miss. The reverse word uses three
   visits per reversed digit. Both senses have the same return
   probability $r$. Restore and report after each comparison. The first
   reply in the pair always continues. The second grants another pair
   only if both passed and both independent priorities fell below the
   one priority retained at A since the trigger. Otherwise stop.
3. A and D match trials by serial trigger and stop. Each reply, including
   the stop, gives DB one pair of fresh central signs and their fair
   follow-ups. Single sharp DB turns give fair outcomes from either
   endpoint. Apply the [paired clock](../skytime/README.md) continuously
   across the entire bank, with no reset at the trigger. D's two dates
   can coincide. At the largest opening 7,757 of 131,072 intervals have
   zero ticks. All count.

The relay check verifies both verdicts from all three positions. The
simulation samples those joint probabilities in batches. A can generate
the priorities by independent sharp AC turns and lexicographic comparison.
The replay uses 64-bit prefixes and checks for ties. Even testing a
potential challenger at every repeat, the expected number of comparisons
is bounded by $2r/(1-r^2)$ per trial before priority filtering. Thus the
chance of any equal prefix over all six banks is below $10^{-12}$.
The priority service is supplied. It has no dependence on the measured
radius or receiver clock. It is separate from enrollment ballots.

## Exact timing law and control

Let $T$ count completed pairs after the initial comparison.
For $j\ge1$, reaching pair $j$ requires $2j-1$ successful openings and
the initial priority highest among $2j-1$ independent priorities. Thus
$$
P(T\ge j)=\frac{r^{2j-1}}{2j-1},\qquad
E T=\operatorname{atanh}r,\qquad
E T^2=\sum_{j\ge1}(2j-1)P(T\ge j)=\frac{r}{1-r^2}.
$$
D receives $L=1+2T$ replies. In the long bank, divide D's average
elapsed ticks by the independently calibrated central rate $v=1/\sqrt2$
per reply to obtain $E L$. No scheduling index measures elapsed time.
Refreshing the priority before every pair gives $E T=r/(1-r^2/3)$.
Closing after the first granted pair gives $E T=r$.

Within this family let $U$ be the chance a fresh contender loses to the
retained priority. The mean is $r E[(1-r^2U^2)^{-1}]$. Equality to
$\operatorname{atanh}r$ on an interval requires $E[U^{2j}]=1/(2j+1)$
for every $j$. These fix the distribution on $[0,1]$ by polynomial
approximation in $U^2$. Uniform $U$ is necessary and sufficient.
The flat mean requires $U=0$ almost surely.

## 2b · Does this distinguish spacetime curvature?

For a static reflector at areal radius $ar$, the central radar interval
in the [static model](../sky/METRIC.md) is $2a\int_0^r ds/(1-s^2)$,
versus $2ar$ in flat space. Allow one common offset and one clock gain.
Fit only the dark and quarter openings. Forecast both other timing banks
using their independent angular counts.

| Return probability | Angular reading | D interval | Static forecast | Flat forecast |
|---|---:|---:|---:|---:|
| 0 | 0 | .99897 | calibration | calibration |
| 1/4 | .250411 | 1.51092 | calibration | calibration |
| 13/128 | .101561 | 1.20546 | 1.20289 | 1.20660 |
| 117/128 | .914465 | 4.10894 | 4.10877 | 2.86855 |

For $n=2^{17}$ trials per bank, condition on the number of replies.
The [renewal bound](../skytime/README.md) gives a mean excess in total
ticks between zero and $B=(1-v)^2/(2v)$ and variance at most
$(v\sum L+B)(1-v)/v$. The root mean square error in normalized time
is bounded by
$$
\sqrt{\operatorname{Var}(L)/n+
(vn E L+B)(1-v)/(n^2 v^3)}+\frac{B}{nv}.
$$
Use Chebyshev with family error .008 across six timing banks and Hoeffding
with .001 across three angular readings. The quarter and dark data bound
any common flat slope above by 2.700. The high and dark data bound it
below by 3.007. This excludes an affine timing curve for the retained
priority experiment at over 99% simultaneous coverage.

**The physical ambiguity has an exact witness.** The same high opening
gives 3.53401 with a refreshed priority and 2.82728 with no further
competition. Even on the retained-priority record, decompose the number
of replies into $1+2\,1_{T>0}$ and $2(T-1)_+$. The first term has the
flat mean. D counts 262,357 ticks through this first part and 118,467
more in the extra service on that very tape. All extra delays are
nonnegative. Thus a flat response plus measured service overhead fits
the same paired dates. The physical prediction requires independent
identification of the angular contrast with areal range and the entire
interval with propagation between the same light events. The clock
advances with replies and supplies no measurement of time between
services. These data distinguish the detectors and leave that physical
identification undecided.

From the RER root run

    d=model/candidate_laws/reciprocal_seam_v5/research/holography/common/settled/skyframe
    .venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v5.research.holography.common.settled.skyframe.delay
    .venv/bin/python -B -m pytest -q -p no:cacheprovider "$d"
