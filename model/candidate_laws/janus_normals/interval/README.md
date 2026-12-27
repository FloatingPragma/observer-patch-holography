# Can a latch predict a turn?

**Janus Normals · two-stage service.** On 80 homes, the fraction of
clear latches predicted a mean cosine of 0.229 in fresh releases.
The directional verdicts gave 0.227. A rival that matches both latch
probabilities predicts 0.056. Home 0 can make this comparison from
the books it receives without learning how many polls anyone made.

This experiment adds a private operation to the
[retained service](../rotor/RETAIN.md). Both instruments share the
same gate. They measure its activity. The final law and independent
elapsed time remain open.

[Plan](PLAN.md) · [Operation](law.py) · [Settlements](run.py) ·
[Reader](score.py) · [Bounds without the two stages](BOUNDS.md)

## 1 · What changes inside an answer?

Keep the first two ordinary answers. Take the signed direction $u$ from
the incoming first page on a return contact, otherwise from the author's
own first page. Keep the signed middle direction $r$. On the last
question $Q$ the home reports whether a latch stayed clear and probes
a direction obtained by turning $r$ around $u$. This adds no public
message or private input for elapsed time.

The second sign on the author's own first page selects **split** for
positive and **bundled** for negative. The middle second sign selects
full sensitivity $s=1$ for positive and $s=1/4$ for negative. Reversing
the pole orientation reverses both signs together. These two switches
are independent fair bits even given the signed directions.

### Two races

Take the first acute port distinct from $u$ in port order and its
opposite. Each poll makes two independent ordinary Normals comparisons
of $u$ with these ports. Write $a,d$ for positive verdicts and $l,t$
for positive second signs. The verdict probabilities are
$p=(1+1/\sqrt5)/2$ and $q=1-p$. The second signs are independent fair
bits independent of the verdicts.

* Both verdicts positive and both second signs negative stop a stage.
  A home runs two stages. At 512 polls without a stop keep the actions
  already taken and advance anyway.
* Otherwise require opposite second signs. In the split service allow
  $d$ alone in stage one and $a$ alone in stage two. In the bundled
  service allow nothing in stage one and any pair except two positive
  verdicts in stage two.
* When allowed, $t$ gives one [ordinary unread turn](../rotor/RETAIN.md)
  and $l$ gives a latch opportunity. Two fresh bits drawn on **every**
  poll accept each opportunity with probability $s$. Once closed the
  latch stays closed. Neither instrument acts on the other.

The [Collider operation](held.mjs) and Python use the same local indexed
tapes. Switching either setting on fixed tapes preserves the stops
and all polls. Let $K$ count turns and $C$ indicate a clear latch.
Only $K$ modulo ten is needed. Two turns permute the ports. A remaining
odd turn uses the existing normal response.

At the last comparison choose the orientation of the booked pole so
that the second sign is $2C-1$. This can flip both signs but preserves
the verdict $w$ and the tie bit. The opening file keeps the original
ticket. **The final pair of signs has changed its law.** Only the verdict
uses the previous directional response. A full two-sign measurement
claim for an ordinary comparison would require a new test.

## 2a · From records to an interval law

The stop probability is $pq/4=1/20$. Divide the probability of a turn
or of a latch opportunity separately by the probability of a stop.
Each instrument has the same ratio $m$ in a stage.

| Service | First ratio | Second ratio | Sum $A$ | Product $B$ |
| --- | ---: | ---: | ---: | ---: |
| Split | $q/p$ | $p/q$ | 3 | 1 |
| Bundled | 0 | $(1-pq)/(pq)$ | 4 | 0 |

Ignore the cap for the calculation. One poll either stops, multiplies
a generating function by $z$ on a turn, contributes zero on an accepted
closure for a clear-latch prediction, or continues unchanged. Summing
the geometric series gives $1/[1+m(s+1-z)]$ for one stage.
Multiplying the two factors gives

$$
G(t)=\frac{1}{1+At+Bt^2},\qquad h=1-e^{i\pi/5},
$$

$$
\Pr(C=1)=G(s),\quad
\mathbb E e^{i\pi K/5}=G(h),\quad
\mathbb E[C e^{i\pi K/5}]=G(s+h).
$$

Equivalently take $T=m_1E_1+m_2E_2$ with independent mean-one
exponentials. Given $T$, draw independent Poisson counts of turns
and latch opportunities, both with mean $T$. Their joint generating
function $G(2-z_1-z_2)$ equals that of the races by the same sum.
This representation follows from the polls. The program never samples
a duration. $T$ uses the mean opportunity count as unit.

The full latch alone stays clear one time in five in either service.
Thinning predicts $16/29$ versus $1/2$. The [two-frequency theorem](../../../../Lean/ObserverPatchHolography/EinsteinBranch/TwoFrequencyClock.lean)
requires two phases with an irrational frequency ratio and vanishing
defects on a common time law. A latch and a damped mean turn do not
provide those premises.

### What the collector predicts

At fixed $u$ the mean $r$ is $u/3$, preserved through any number of
these unread turns. Each turn has the [modular description](../rotor/RATE.md#which-modular-interval)
of the retained reference. The terminal probe still reduces the mean
signed direction to $u/9$. Define

$$
a=(Q\cdot u)(r\cdot u),\quad b=Q\cdot r-a,\quad c=Q\cdot(r\times u).
$$

Given these settings, $\mathbb E w=a+b\Re G(h)+c\Im G(h)$.
For $\mathbb E[Cw]$ replace $a$ by $aG(s)$ and $h$ by $s+h$.
The [exhaustive test](test_law.py) sums over all booked probes,
directions and ten turn residues. It checks both latch orientations.

The calibration reader sees the first two signed answers and the
latch signs. A candidate source is impossible if its first signed
answer is ever opposite the author's middle answer. The true source
survives by the ordinary projection rule. The data must leave a
unique choice. For full and thin clear frequencies $P,p_*$ set

$$
U=1/P-1,\quad V=1/p_*-1,\quad
\widehat A=(16V-U)/3,\quad\widehat B=U-\widehat A.
$$

These equations identify the two ratios up to order within the
two-stage class at population probabilities. They use no observed
last verdict. In finite data the bundled estimates of $B$ were
−0.055 and −0.170. The reader keeps those extrapolations in the
predictions. They have no interpretation as negative physical rates.

## 2b · Predictions across complete settlements

Collectors 0 and 19 on Level 0 and 0 and 79 on Level 1 agree on
every book. Calibration identifies all 100 sources, including the
returns from 2 and 8 respectively to 0. Only one collector counts.
Each line below uses fresh verdicts after calibration. Each pair
lists the cosine and sine.

| Homes | Service | From latches | From verdicts | Joint with full clear | Joint with thin clear |
| ---: | --- | --- | --- | --- | --- |
| 20 | Split | .229, .347 | .227, .353 | .134, .075 | .216, .225 |
| 20 | Bundled | .201, .267 | .207, .270 | .150, .060 | .212, .174 |
| 80 | Split | .229, .360 | .227, .358 | .133, .076 | .224, .228 |
| 80 | Bundled | .205, .264 | .203, .266 | .146, .062 | .207, .182 |

Every measured component covers the law prediction within simultaneous
99% half-widths below .024 for verdicts and .034 for joint readings.
Propagating the calibration intervals separately gives radii below .033
and .020 respectively. These cover the same predictions.

### Three ways to disagree

* **Count only polls and messages.** Under a switch-blind response the
  contrast $\sum \mathrm{switch}\,c w/\sqrt{\sum c^2}$ has conditional
  mean zero. Split counts positive. The observed values are 10.99 and
  12.22 against a threshold of 4.51. Condition on signed inputs and
  questions, leaving the independent switch signs random.
* **Use two independent exposures matching the marginals.** On oblique
  $r$ with $Q=\pm r$ take $w\operatorname{sign}(Q\cdot r)$ at full
  sensitivity. Independence predicts zero clear-minus-closed difference.
  The law predicts .446 and .540 for split and bundled. The observers
  find .423 and .560 on 20 homes and .456 and .550 on 80. All four
  half-widths are below .108.
* **Use one exposure supported on zero and one positive value.** The
  [sharp variation bound](BOUNDS.md) gives alternatives matching both
  population latch readings exactly. Their mean cosines of .056 and
  −.059 both miss. As an additional analysis, even allowing arbitrary
  common Poisson exposure distributions independent of the directions,
  question and sensitivity within each service, the measurements put
  positive lower bounds on the fraction above four. The score minus
  its uncertainty exceeds 5.7% and 16.1% on 20 homes, 4.7% and 15.4%
  on 80. Finitely many such readings leave the mean unbounded.

### Errors and remaining alternatives

Assume independent random tapes. For the projections fix both switches,
signed inputs and probes $Q$, leaving private last poles fresh. Project
$w-a$ or $C(w-a)$ onto the two columns $X=(b,c)$ by least squares.
These are held measurements of the two components. Each outcome has
range width at most two at fixed settings. For a component combination
$v$ use half-width $Z\sqrt{v^\top(X^\top X)^{-1}v}$. The aligned
difference uses $Z\sqrt{1/n_1+1/n_0}$ conditional on the clear and
closed counts. A latch rate uses $Z/(2\sqrt n)$. The extra tail score
adds the independent calibration contributions in quadrature as in
[the reader](score.py). Its coefficients were fixed before reading
the verdict panels.

Here $Z=\sqrt{2\log(256/0.0099)}$ gives a two-sided Hoeffding budget
for up to 128 comparisons by union bound. For the forecast evaluate
the largest denominator change $e$ over the four calibration corners.
The denominator is affine in the two reciprocals. If its estimated
modulus is $d>e$, the reciprocal changes by at most $e/[d(d-e)]$.
Coupling all 1,310,720 trials to the uncapped model costs at most
$2\cdot1310720(19/20)^{512}<0.000011$. No stage hit the cap.
The fixed pseudorandom seeds permit replay. Probability guarantees
refer to the independent-draw model.

The comparison detects shared activity under this gate. A table sampling
the same final pair directly, reversing the stage order or inserting
silent waits can preserve the readings. Neither the absolute rate nor
a unique duration for an individual answer follows. A clock test would
need a separate instrument sensitive to such waits on the same events.

## Replay

Set KERNEL to the [pinned Janus directory](../RESULTS.md#replay).
The Collider now also has a different level-indexed kernel. This
experiment uses the three Janus files checked by [kernel.py](../kernel.py).

~~~sh
set -o pipefail
m=model.candidate_laws.janus_normals.interval
d=model/candidate_laws/janus_normals/interval
python -B -m "$m.run" "$KERNEL" 8 | diff "$d/counts.jsonl" -
python -B -m "$m.score"
OPH_REPLAY_KERNEL="$KERNEL" python -B -m pytest -q -W error --confcutdir="$d" "$d"
~~~

The [records](counts.jsonl) alternate calibration and fresh panels.
Each SHA-256 covers the Collider JSON lines with LF, including the seed,
settlement digest, delivered pages, and separate cap and poll counts.
Python checks each field before scoring. The calibration rows contain
the two switches, latch sign and count. The test rows insert the five
[projection integers](../rotor/rate.py) before the latch sign and the
verdict before the count. The reader receives only the book and its
previously identified source list.
