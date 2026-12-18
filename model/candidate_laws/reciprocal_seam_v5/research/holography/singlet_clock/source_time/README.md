# Can a charged flight tell a change of source from a change of rate?

**2a · Yes on a prepared line.** The sender of a charge
can recover all three means of the neutral that it crosses.
The same sender can time the interval between two passages
of the central link. With the neutral varied across the
four [polar settings](../../common/settled/skyflight/SHARED.md),
the interval stays at six release units. The paired tally
slows down. All 36 comparisons away from the centre
distinguish the two rate ratios.

This tests an extra hypothesis about the
[paired clock](../../common/settled/skytime/README.md).
It excludes reading its relative tick rate as the factor
multiplying the release duration **at a fixed number of
matched comparisons** in this experiment. The paired
counter itself runs at its predicted rate. The preparation
is a neutral on the guide. Its identification with a
physical gravitational source remains open.

The [ten-filter comparison](FILTERS.md) uses that charge
to predict a separate two-neutral exchange measurement and
the paired rate. Giving both neutrals a shared random sign
breaks the prediction while preserving each input alone.

At [D's actual ticks](TICKS.md), a running H,Y oscillator
bounds D's rate even when reset time depends on the records.
Later ticks alone can confirm a wrong calibration. Changing
the delay inside every pair distinguishes it.

On [two moving preparations](motion/README.md) the two
clock scans resolve individual flight lengths from mixed
arrival frequencies. A [linear response measurement](motion/LIMIT.md)
finds a window dependence even at zero phase gradient.

[Plan](PLAN.md) · [Flight](flight.py) · [Experiment](experiment.py)
· [Counts](counts.json) · [Two inverses](inverse.py)
· [Comparison](audit.py) · [Checks](test_source_time.py)

## Which records are shared?

Use [World fork 204](../../common/settled/sky/METRIC.md#2a--which-records-cross-the-cut),
Level 202 job 20261216-v5-r13952-02, seed 2026120202, shot zero.
The manifest SHA-256 is
`e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`.
The [opening](../../common/settled/returns/sites.json) has SHA-256
`1cd50eb7958cbed07ce2a23c147255b22dd42020e21bd3d6f2a5b288e03c1110`.
Add 1,600,534,000 to the addresses. The seven receivers
can match these homes on all 28 displays. The archive gives
one D result. The following are simulated continuations.

| Home | D | B | A | C | H | J |
|---|---:|---:|---:|---:|---:|---:|
| Address | 782 | 777 | 730 | 731 | 728 | 776 |
| Priority to next | 28 | 27 | 31 | 19 | 20 | |
| Electric link to next | 0 | 0 | 0 | 0 | 1 | |

1. Use the [complete polar search](../../common/settled/skyflight/shared.py)
   on fresh copies of D. Every search gives one sign.
   Route the neutral to A or C accordingly. A sharp AC
   pulse then supplies an independent fair bit. Restore
   the sign's position by a complete exchange if needed.
   The paired clock reads these signs and bits continuously,
   two preparations at a time.
2. Launch the neutral on AC along the chosen X, Y or Z
   axis with that sign. Use the
   [six-home preparation](../../common/settled/sky/sky.py).
   Keep the same sign on retries. X needs an empty-helper
   test with total success one half per attempt. Z needs
   no rotation and Y needs one AC turn. The denominator
   is a completed preparation, including every subsequent
   outcome. Preparation and retries are outside the timed
   flight.
3. Add a sharp charge of $-3$ or $+1$ in thirds at D or J.
   The other homes are vacant. Use the sealed order CH and BA,
   then HJ, DB and AC, repeated six times. The charge may
   cross the moving neutral. The sender only tags and detects
   charge. Use the [two phase settings at the mirror and
   eleven at the sender](../dimer/exchange/echo/README.md#two-tags-and-one-final-question).
   Ask whether the charge returned. No path, neutral sign
   or internal label enters this reader.
4. Repeat on copies changing only the AC field in the
   outward direction, by one for the negative and minus
   three for the positive. Record the two oriented fields
   with the charge on either side at each setting. In the
   standard bank at D with negative charge, no added phase
   and the original field, the first $2^{21}$ trials also
   supply the paired tape. The remaining shots and all
   other settings use separate copies.

## How one charge reads the source

Write $u$ for the three mean neutral signs on AC. The
eleven sender probabilities with an untouched mirror
obey $y=b+Mu$ by linearity in the prepared mixture.
Calibrate on the six poles. Average their answers to get
$b$ and take opposite half differences to get the columns
of $M$. Use least squares. No mixed launch is in that
calibration. The four combinations of charge and sender
each give a smallest singular value above .108. The rank
is stable under the stated errors.

Across 48 ordinary comparisons the largest vector error
is below .0000065 with simultaneous radius below .000154.
All 528 held mirror frequencies agree. Repeating the test
with a copy of the charge position at each comparison
removes the dependence on the neutral. Every hop on that
record is a scalar times a permutation on the neutral and
every stay a scalar times a unitary. Thus the probabilities
of recorded paths are independent of its input. All 48
copied banks fail the original calibration.

## Why the time reading survives a collision

Use the highest harmonic $Z$ of the signed mirror difference.
The [first-return argument](../dimer/exchange/echo/README.md#a-work-difference-times-two-passages)
selects two charge paths. One stays at the sender. The
other goes straight out and back. The neutral could have
left different records on those alternatives. Let $S,R$
map the two initial neutral positions to their final
amplitudes along the staying and returning paths after
removing the corresponding one-charge factors.

A charge crossing a vacancy or a neutral has the same
electric cost and hop amplitude. On that hop swap the
two neutral positions. On a charge stay leave them alone.
On every other active contact use the ordinary neutral
exchange. With $e_i$ the seat vectors its matrix is

$$
 I-\frac{1+i}{2}(e_i-e_j)(e_i-e_j)^* .
$$

Starting with columns $e_A,e_C$, multiply in the order
above. The moving charge stays on the first comparison,
moves five times, waits once at the mirror, then moves
five times back. For **either** direction the
[dyadic product](test_source_time.py) gives

$$
 S^*R=\tfrac12\begin{pmatrix}i&1\\1&i\end{pmatrix},
 \qquad Z=Z_{\rm alone}\,(i+u_X)/2 .
$$

The single harmonic is blind to $u_Y,u_Z$ even though
the full sender scan identifies both. Its phase can change
with $u_X$ at fixed duration. Dividing the two field
readings cancels this factor without measuring the neutral.

Specifically, the AC crossings are at records four and ten.
At either charge the field-work difference changes by
$1/3$ in the [work calibration](../dimer/work/README.md).
The two half prices on the hops and five interior prices
therefore give $\arg(Z\overline{Z'})=T/18$ with $T=6$.
The angle reader uses just the two measured fringes and
four link values. It keeps all consistent intervals in
$[0,90]$. The copied control leaves this full range tied.

## Two different rates

Divide each timed interval by the one at the central word
for that sender, preparation axis and charge. Compare
with the paired rate divided by its measured centre for
the same axis. Ranges enclose all simultaneous intervals
over the indicated settings.

| Polar word | Contrast | Paired rate ratio | Electric duration ratio | Changed release ratio |
|---|---:|---:|---:|---:|
| 0101001 | .59375 | .7956–.8113 | .9981–1.0018 | .8022–.8073 |
| 01 | .75 | .6531–.6679 | .9982–1.0019 | .6548–.6681 |
| 0001011 | .875 | .4732–.4911 | .9982–1.0019 | .4207–.5478 |

The changed rule multiplies every release generator by
$\sqrt{1-|u|^2}$ after preparation. This inserts the
proposed slowdown as a sensitivity check. The modified
neutral overlap need only be common to both fields and
nonzero. All 36 changed comparisons away from the centre
admit the inserted rate and exclude one. All 36 fail
the unchanged source calibration. A rate change can
therefore spoil a source estimate if the separate time
comparison is omitted.

**2b · Physical limit.** The clocks refer to different
operations matched on the same preparations. One counts
ticks per pair of trials. The other times a specified
piece of the flight in electric units. This comparison
does not measure how many release comparisons fit a fixed
proper interval. Nor does it test a shift that rescales
the electric standard itself. A clock and a returned
physical signal matched across that variation would
distinguish these interpretations. No intrinsic frequency
or species identification follows from the six units.

## Uncertainty and replay

Use grouped binomial draws with $N=2^{42}$ copies per
sender question. These are counts generated from calculated
probabilities. The chronology of the paired prefix uses
independent signs and fair bits, with the charge returns
sampled separately within each sign. Include those returns
in the corresponding aggregate. Use the
[fringe disk bound](../dimer/exchange/echo/README.md#sampling-and-scope)
with failure budget .005. For the individual frequencies
use at most 8,192 questions and
$e=\sqrt{\log(2\cdot8192/.0025)/(2N)}+10^{-10}$.
For a true vector of length at most one the calibrated
residual per entry is bounded by $c=(2+\sqrt3)e$.
Thus the vector error is at most
$\sqrt{11}c/\sigma_{\min}(\widehat M)$. Add the norm
of the held row times this radius to $c$ for each forecast.
At the same estimates with allowances for $2^{24}$,
$2^{28}$ and $2^{32}$ trials the number of rate exclusions
is 0, 33 and 36 respectively. These are resolution checks,
without fresh draws at the smaller sizes.

For the paired clock let $a$ be its rate per pair and
$L$ the independent waiting time to each tick from reset.
The [renewal tail](../../common/settled/skytime/README.md#why-the-square-root-appears)
gives

$$
 F(z)=E[z^L]=1-\frac{1-z}{\sqrt{1-z+a^2z}} .
$$

For $k$ ticks observed in $M=2^{20}$ pairs, test the
upper tail using $F(.997)^k/.997^M$ and the lower using
$F(1.003)^{k+1}/1.003^M$. These follow by applying
Markov's inequality to the sum of the first $k$ or $k+1$
waits in the exponent. The upper tail at zero gives no
lower bound. A divergent transform gives no upper bound.
Invert at $.0025/24$ per tail across twelve tapes.
The three budgets give at least 99% joint sampling
coverage. All bounds refer to the stated simulation.

With the [Collider and requirements](../dimer/README.md#reproduce)
run

```sh
m=model.candidate_laws.reciprocal_seam_v5.research.holography.singlet_clock.source_time
python -m "$m.experiment"
python -m "$m.audit"
python -m pytest -q --noconftest -o consider_namespace_packages=true --pyargs "$m"
```
