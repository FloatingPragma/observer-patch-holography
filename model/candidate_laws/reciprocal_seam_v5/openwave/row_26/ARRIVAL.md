# Can an arrival slow a clock like a static source?

**OW-26 and OW-27 · 2a.** Yes, on a particular local counter.
The chance of an arrival also predicts a separate transfer test.
The change in squared clock rate between successive receivers is
exactly the probability of a signal turning back in that interval.
**2b.** The [tagged returns](PROMPT.md) exclude the simplest
identification of that counter and travel time with one static metric.
This leaves the strength and even the presence of a force undecided.

[Plan](ARRIVAL_PLAN.md) · [Simulation](arrival.py) · [Receipts](arrival.json)
· [Checks](test_arrival.py) · [Finite implications](Arrival.lean)
· [OpenWave observation and theorem chain](README.md)

## Who compares what?

Use the [two World lines][walk] from v5 job `20261216-v5-r13952-02`,
Level 202 shot 0. The [manifest](../../cloud/receipts/level202-r13952/manifest.json)
has SHA-256 `e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`.
The archive supplies the names and ordering. All dynamics below are
simulated follow-ups on fresh preparations.

* Number the seats from zero. Contact $i$ joins seats $i,i+1$.
  [Ten homes](../baryons/GUIDE.md) start at 1557806147–1557806144.
  Charged round trips from both ends set the ruler with the extra
  contact 1–6 blocked. There are eight contact intervals.
* The [fork 204 extension][ext] starts at 1600534550–1600534729.
  The seven receiving journals give the same unit increments in all
  six intervals, with straight increments in all 28 World views.
  The extension's SHA-256 is in `arrival.json`. Both complete seat lists,
  priorities and schedules are there too.

On either line, set all links to zero. Put one neutral single (4) at
seat 0 among vacancies. Freeze the exterior. Release at contact zero,
record the outgoing side and count a refusal as a failed launch.
One turn of $H=(\pi/4)(I-X)$ exchanges 40 to 04 with probability
$\alpha=1/2$. An independent calibration gave 262124 departures in
524288 trials. On departure the next occupied contact is 1.

At contact $r$ a second 4 waits at $r+1$. Hold **both** links touching
it closed until the detection question is settled. Keep the original
appointments, including waits. At each scheduled visit of 0 and $r$
ask about the incoming signal on the inside of the line before turning.
Stop on the first return or arrival. In the monitored arm record the
intermediate positions too. In the coherent arm the two end questions
remain active and no interior copy is made. A timeout uses a blank
receiving pair 04. Isolate the result until the common trial close.
The holder at $r+1$ now compares occupancy before and after one
isolated visit of $r$. This instrument requires a controller, a
reset and the extra single. It is not a freely moving clock.

## Three predictions from one departure frequency

Every monitored interior turn gives two equally likely outgoing
seats. The next touching contact is its neighbour on the selected
side. Hence $2p_j=p_{j-1}+p_{j+1}$ for the probability of hitting
$r$ before 0, with end values 0 and 1. Absorption is certain since
every $r$ turns carry probability at least $2^{-r}$ of exit. Constant
differences give $p_j=j/r$ and **per launch** $u_r=\alpha/r$.

1. On arrival the pair 44 cannot change the far answer. On a miss
   the far 4 leaves with probability 1/2. The before and after reports
   disagree with probability $D=(1-u_r)/2$. Feed those reports and
   two independent fair transfers on fresh 04 copies into the
   [paired counter][counter]. Its inputs differ from the angular
   experiment. It ticks and resets on a disagreement or whenever
   the transverse tallies since reset agree. Neither range nor the hit
   bit enters the counter. With independent trials the mean wait is
   $1/\sqrt D$ (below). Relative to the ideal blank rate $1/\sqrt2$
   the squared rate is $F_r=2\nu_r^2=1-u_r$.
2. On independent copies leave two receiver visits coherent, with no
   other contacts active. A full swap empties the far seat exactly on
   a miss. The empty fraction therefore predicts $F_r$.
3. On a separate line without a parked single, register the largest
   contact $M$ reached before return or the far end $R$. Reaching
   $r+1$ implies reaching $r$. For $1\le r<R$,

$$
\Pr(M=r)=u_r-u_{r+1}=F_{r+1}-F_r
=\frac{\alpha}{r(r+1)}=\int_r^{r+1}\frac{\alpha}{s^2}\,ds.
$$

The first bin has probability $1-\alpha$ and the saturated last bin
$\alpha/R$. On the guide 13136 of 524288 launches turned in bin 4
(.025055 against .025). On the fork the count was 13072 (.024933).
This is an inverse-square interval **count**. It has no force units.

| Path and range | Predicted $F$ | Measured $2\nu^2$ | Two visits empty | No interior copies, $2\nu^2$ | Separate final answers, $2\nu^2$ |
|---|---:|---:|---:|---:|---:|
| Ten homes, 4 | .875000 | .871945 | .875034 | .849140 | .982519 |
| Ten homes, 8 | .937500 | .938496 | .937023 | .855610 | 1.000186 |
| Fork, 4 | .875000 | .875238 | .875282 | .849647 | .986732 |
| Fork, 6 | .916667 | .916958 | .916025 | .855141 | .994448 |

Sampling can push the final estimate above one. The [native
check](test_arrival.py) repeats the gate tests with both 4s in the
ordered sector. The [survey][prop] uses exact dyadic propagation
until unresolved probability falls below $10^{-12}$ in each arm
within 1536 writes. The simulation draws from these calculated
probabilities. It counts unresolved copies as misses. The separate
excursion survey samples positions turn by turn.

A second timing check counts traversed contact intervals, including
the initial departure, conditional on reaching the far end. Starting
at $j$ after departure, let $g_j$ be expected remaining steps times
the indicator of success, averaged over all continuations. It obeys
$g_j-(g_{j-1}+g_{j+1})/2=j/R$ with zero end values. Substitution gives
$g_j=j(R^2-j^2)/(3R)$. Conditional on success the entire outward
walk thus averages $1+g_1/p_1=(R^2+2)/3$ steps. The ten-home
guide gave $716480/32609$ against 22. The fork gave
$547266/43230$ against $38/3$. These counts include detours.
They differ from the source appointments on a tagged prompt path.

## Which readings survive a change of apparatus?

* [No intermediate record](../row_04/coherent_exit.md). With only
  end monitoring, conditional arrival obeys $q_1=1$ and
  $q_{r+1}=1/(4-2q_r)$. The first distinction is $3/10$ against
  $1/4$ at four intervals. At eight, $q_8=99/338$.
* Compare two independent **final** answers with the same blank
  instead. Each is positive with probability $(1+u_r)/2$. Now
  $2\nu^2=1-u_r^2$.
* [Reverse a phase](SOURCE_PHASE.md). The same exchange-energy
  distribution permits certain departure and certain refusal.
  Even matching every single-launch frequency leaves temporal
  correlations that change the clock. Conversely the even and odd
  preparations both give half departures with exchange prices 0 and
  $\pi/2$. Arrival alone cannot weigh the source.
* A [charged version](../action/resistance.md) changes the apparent
  radial coefficient through one detuned link at constant electric
  price. These controls keep the registered law fixed.

## Timing and uncertainty

With fresh fair transfers, no tick through $n$ requires no disagreement
and no transverse return through $n$. The lazy difference walk has
return probability $\binom{2n}{n}/4^n$ at $n$. Its generating function
is $(1-z)^{-1/2}$, so first-return decomposition gives that same
sequence for survival through $n$. Thus the first tick $T$ has

$$
\Pr(T>n)=\binom{2n}{n}((1-D)/4)^n,\qquad
G(z)=\mathbb E z^T=1-\frac{1-z}{\sqrt{1-(1-D)z}} .
$$

Summing survival gives $1/\sqrt D$. See the [renewal
identities](../../research/holography/common/settled/skytime/Interval.lean).
For $m$ attempts the $k$th tick occurs by $m$ iff the first $k$ waits
sum to at most $m$. With $k=\lfloor m(\sqrt D\pm.005)\rfloor+1$,
Markov's bound on the appropriate tail is $G(z)^k/z^m$, using
$z<1$ for the upper rate and $z>1$ for the lower. Interval arithmetic
checks each bound below $e^{-12}$. With 58 clocks and 101 binary
fractions (Hoeffding, .004), the joint failure bound is below .001.
Allow an additional $10^{-12}$ on rates from the cutoff.
These are simulation checks on the stated independent copies.

Two exploratory cutoffs failed. A bin missed by .001207 against
.0012. The largest error in the **squared** independent-answer
comparison was .006198 against .005. The probability bounds above
apply to raw rates. The draws were retained. The
[following comparison](RULER_PLAN.md) used fresh samples.

[Lean](Arrival.lean) checks the implications from the harmonic
recurrence, renewal rate and detector hypotheses, the two counting
identities and the conditional metric steps. The apparatus, dynamics
and travel-time assumptions are separate. Run the [replay](PROMPT.md#replay)
for all three studies.

[walk]: ../../research/holography/common/settled/walk/README.md
[ext]: ../../research/holography/common/settled/walk/extend.json
[prop]: ../../research/holography/common/settled/walk/survey.py
[counter]: ../../research/holography/common/settled/skytime/README.md
