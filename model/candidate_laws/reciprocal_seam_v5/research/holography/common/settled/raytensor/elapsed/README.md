# What the charge clock reads through the retries

**2a · Measurement.** Counting every proposal in a serial replay
increases the squared rate of A,C ticks per unit H,Y charge phase.
At unit gain the part unchanged by reversing the drive is **202 ± 42
parts per billion** relative to the vacuum rate squared. With just
the first pair timed per opportunity that part is consistent with
zero. Both registrations give the same distribution of A,C answers.

**2b · Consequence.** On this registration the serial clock disagrees
with both proposed rulers. The first-pair clock agrees with the mark
ruler. At the common gain the measured rates admit both rulers.
[Six observers' directions](TANGENTS.md) give an additional test
independent of how fast the proposals arrive. Their reduced clock
records have the same law, yet the full ruler requires different
rates. A separate set of H reports resolves the ordering of four
predicted rates. Whether a free instrument on those paths actually
reads them remains open.

[Plan and addresses](PLAN.md) · [Collider replay](charge.mjs) ·
[Experiment](experiment.py) · [Terminal hits](returns.json) ·
[Reader](reader.py) · [Checks](test_elapsed.py)

## What is timed

Use the [centrally referenced aperture](../coincidence/CENTRE.md).
A,C compare a polar pair at the displaced setting. They write a tick
on the first disagreement or first return to equality of two fresh
transverse tallies. The [clock sampler](../coincidence/MEASUREMENTS.md)
counts completed opportunities. Its angular companion also records the
cost of making them. This comparison asks what changes if a running
material clock includes that cost.

* A binary answer needs one admitted local pilot and independently
  one admitted central pilot. Each proposal succeeds with probability
  7/32. A failed filter on an admitted pilot contributes zero score
  and stays in the sample.
* Two fresh answers make a pair. Repeat a split pair until agreement.
  Complete the confirmation even when masking will substitute a fair
  result. One completed opportunity uses this single masked answer
  for both polar signs.
* D receives the pilot proposals on matched copies in sequence.
  In the **serial** experiment D makes one DB comparison for every
  proposal. In the **first** control D receives only the proposals
  for the first pair of each opportunity. Both use the same complete
  confirmation and masking rule. The latter control leaves the
  remaining work outside the replay.

H splits a positive unit between H and Y before the replay. On a
separate bank for each endpoint, H and Y make their second comparison
and record which one holds the charge. The four windows end at the
first pair, the first confirmation, the first tick and the second
tick. The last is held back. H and Y receive no outcomes, retry
totals or pilot addresses. The initial setting, matching of endpoints,
availability of the pilot tapes, external masks, and one DB comparison
per received proposal are supplied. H,Y time D's replay only.
Measuring the duration of producing the tapes would need a further
registration.

## How to read an interval without counting proposals

Use the [ten-home charge preparation](../clockpath/README.md).
The [full gate check](../clockpath/probe.py) isolates the neutral DB
motion from the relative electric phase on H,Y. The two charge
locations have diagonal prices 4/108 and 5/108 during each DB
comparison. The two HY pulses have equal exchange strength π/4.
Write $l$ for Y's one-pulse probability and $h=2l(1-l)$. The two
paths to Y contribute equal moduli. For an intervening random phase
with mean phasor $Z$ the measured probability after both pulses is

$$
P_j=h[1+\operatorname{Re}(e^{i\phi_j}Z)].
$$

Put a reference delay before the window, 84 or 254 DB comparisons.
The [pulse formula](../clockpath/README.md) places the empty
phases in the upper half circle, near π/4 and 3π/4. The empty
proportions give $x_j=\cos\phi_j=P_j(0)/h-1$. Solve the two equations
with rows $(x_j,-\sqrt{1-x_j^2})$ and right sides $P_j/h-1$.
The [reader](reader.py) requires absolute determinant above .9.
It needs neither a charge price nor an angle for any individual
retry. The branch choice concerns only the calibration. Long windows
can cross many periods. Marking the charge between pulses removes
the interference and both calibrated quadratures include zero.

Call the recovered phasors through the first pair, confirmation and
tick $A,S,T$. Let $c$ be the confirmation probability per pair,
$d$ the probability of a disagreement per opportunity. Retry counts
are independent of which label eventually wins since each attempt
is fresh. The same holds for the number of proposals to admission.
The first control has effective $c=1$ for timing, keeping the original
$d$. A geometric sum and the [first-return law](../coincidence/PROOF.md)
give

$$
S=\frac{cA}{1-(1-c)A},\qquad
T=1-\frac{1-S}{\sqrt{1-(1-d)S}} .
$$

Indeed the probability of no tick through $j$ opportunities is
$\binom{2j}{j}[(1-d)/4]^j$. Sum this survival series at $S$ and
multiply by $1-S$ to obtain $1-T$. The mean opportunity count is
$1/\sqrt d$. The unwrapped mean phase between ticks is therefore
the mean phase per first pair divided by $c\sqrt d$. The common
pair factor cancels between drives. This inference uses the tested
renewal law. Taking the argument of a mean phasor would in general
give a different answer.

Invert the two complex equations and require real probabilities and
the original square-root branch. The two-tick prediction $T^2$ agrees
with the independent terminal bank at every setting. For the rate
comparison avoid estimating the same slot cost twice. Elimination gives

$$
F(S,T)=\frac S{(1-T)^2}-\frac S{1-S}
       =\left(\frac A{1-A}\right)^2 c^2 d.
$$

The ratio of real parts to the corresponding vacuum reading gives
the squared rate ratio when the real prefactor is nonzero and the
pair clock law is unchanged. The reader bounds the differential
of $F$ over the whole measured box before taking the ratio.

## What changes when the clock keeps running

The table gives changes in squared rate relative to vacuum at the
same setting, in parts per billion. The two right columns are
[predictions](../centred/README.md) on the rest tangent.

| Gain and drive | Serial | First pair | Mark | Full |
|---|---:|---:|---:|---:|
| 1 positive | −116481 ± 42 | −116684 ± 48 | −116683.4 | −117364.1 |
| 1 negative | 116885 ± 42 | 116683 ± 48 | 116683.4 | 116002.6 |
| 7/128 positive | −349 ± 42 | — | −349.0 | −349.0 |
| 7/128 negative | 349 ± 42 | — | 349.0 | 349.0 |

An independent calculation explains the sign. Put
$v=-EB^2/28$, $B=2/5$, $s=\sqrt3/2$, $z=4/(3\pi)$ and
$E=\pm\text{gain}^2/36$. The binary probability is $1/2+v$,
so $2c=1+4v^2$. Agreement takes fewer pairs on average under either
drive. The opening is $Q=1/2+zsv/(1+4v^2)$ and $d=Qs^2/2$.
Thus the first control reads $2Q$ and the serial clock reads
$2Q(1+4v^2)^2$. Averaging opposite drives subtracts the angular
response exactly. The remaining serial excess is $8v^2+16v^4$,
or 201.562 parts per billion at unit gain. The full ruler subtracts
a positive term from $2Q$.

The [sufficient binary reader](../affinity/README.md) fixes the
mean number of labels at $2/c$ for this answer on opposite drives.
With a common positive mean cost per label the same correction
follows by summing those costs. Changing the retained evidence,
service rate or parallelism can change the timing. At the common
origin the correction starts at degree four in displacement, so
the central second-derivative comparison cannot detect it.

## A delay invisible even to the second tick

The held prediction tests a restart. It cannot certify a unique
elapsed time. Here is an explicit competing registration for the
vacuum tick. On a fraction of the windows ending at 20 or 200
receipts, delay the terminal query. Move probability $10^{-4}$
from each of the two bins to a mixture of stops at 561, 789 and
1017. Solve for positive weights preserving total probability,
mean cosine and mean sine at the charge frequency $1/108$.
All new stops come later. The [control](test_elapsed.py) preserves
both terminal frequencies through one and two ticks to within
$10^{-14}$ while increasing the mean phase by between .0012 and
.0013 radians. The altered service changes timing alone.

**A direct check with D.** Keep D's total number of received
comparisons through each terminal query, including any extra
holds. On independent H,Y trials use the single pulse and the
84 and 85 comparison windows. On the calibrated upper branch the
difference of the two recovered angles gives **.00925926 ±
.000000003 radians per comparison**. The unchanged electric
generator on the specified enrollment adds the same phase on
every such comparison, even through a wrap. The independent
[counts](hand.json) therefore measure **.782019 ± .000001 radians
per vacuum tick**. The [reader](hand.py) detects the delayed
control. In the original serial replay D and H,Y together give
−116479 ± 36 and 116888 ± 36 parts per billion for the two unit
drives. The common positive phase per comparison cancels in
these ratios. This check can read a different stop distribution
without using a renewal inversion. It requires the public total
and the same running apparatus throughout.

Use $N=2^{61}$ grouped trials per receipt histogram up to
$M=10240$. Store the first two sums and a digest over little-endian
signed 64-bit counts in increasing order from one. To reproduce
the same bins across platforms, use the probability generating
function for one pair $A(x)=[7x/(32-25x)]^4$. Substitute it for
$A$ in the two stopping equations. The coefficients of $T(x)/(1-x)$
are the cumulative probabilities. The simulation encloses these
with 512-bit ball arithmetic before rounding to a grid of width
$2^{-39}$. It requires one unambiguous integer per bin.
The [test](test_elapsed.py) checks the mean against the unbounded
law within $2\cdot10^{-8}$ receipts, included in the radius.
Hoeffding bounds the second moment above by the measured second
moment plus $M^2\sqrt{16/N}$. With this upper bound $V$ the
Bernstein radius for the mean is $\sqrt{64V/N}+64M/(3N)$.
The two bounds and the three charge proportions add at most
$18\exp(-32)$ to the simultaneous sampling exception for the
three original histograms. The delayed control is a separate
test of the apparatus.

## Precision and replay

These are grouped simulations of independent terminal questions,
conditional on the stated preparation. Each bank represents $2^{68}$
Bernoulli trials. The Collider computes the charge probabilities
once for each intervening length through 20734. The experiment
combines them with the waiting distributions, using at most 400
pairs and 10240 proposals per tick. The two-tick bank convolves
two independent durations. Since $cd>.09$, 400 pairs without a tick
have probability below $.91^{400}$. Fewer than 1600 admissions in
10240 proposals have probability at most $\exp(-80)$ by Hoeffding.
The [independent calculation](test_elapsed.py) checks every rounded
sampling probability against the infinite series with ball arithmetic.

The reader uses $\sqrt{16/N}+2\cdot10^{-11}$ per proportion,
including that numerical check. For 55 questions the simultaneous
sampling exception is at most $110\exp(-32)$. These bands describe
the simulated comparisons. They omit uncertainty in preparing the
input, the ideal reference mask and the physical meaning of the
endpoints.

Use Python with the repository requirements. For the independent
[Collider](https://github.com/muellerberndt/large-defect-collider/commit/bdc6d678ede93b2f9f143dc8f764bf515510fa3f)
replay set `OPH_LDC_ROOT` to that checkout and use Node 22.
The script checks both source files before using the release gate.
From the OPH root run

~~~sh
m=model.candidate_laws.reciprocal_seam_v5.research.holography.common.settled.raytensor.elapsed
python -B -m "$m.experiment"
python -B -m "$m.reader"
python -B -m "$m.hand"
python -B -m "$m.tangents"
python -B -m pytest -q -W error --runxfail -o consider_namespace_packages=true --pyargs "$m.test_elapsed"
~~~

The first command uses the OPH generator. The tests run the Collider
when its checkout is set. To regenerate the terminal counts use
`python -B -m "$m.experiment" --ldc "$OPH_LDC_ROOT" --write` and
`python -B -m "$m.hand" --ldc "$OPH_LDC_ROOT" --write`.
