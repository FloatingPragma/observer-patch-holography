# A persistent charge oscillation after the meters leave

**2a · The two preparations agree at each setting.** The
lower counts oscillate near .79762 radians per four-record
list with left offset zero and .86726 with offset one. Two
homes read each preparation independently, starting just
after acceptance and again 1,000,003 lists later. At either
setting every accepted preparation passes the [product
exclusion](STABILITY.md). The apparatus is expensive and
selective. Out of a million launches, roughly 15 to 24 pass.

[Plan, addresses and settings](PREPARE_PLAN.md) · [Meter](meter.py) ·
[Terminal readers](after.py) · [All attempts, retained counts and fits](herald.json) ·
[Controls](test_meter.py)

## What is supplied

Keep the [registered nine-home guide](PLAN.md) and its
[Collider release](REPLAY.md). These are new simulations
using OPH measurement operations around the pinned release.
Supply three things in preparation.

1. Two copies of the sharp positive triple 1 2 3 on the
   specified seats with three lower singles elsewhere.
2. Repeatable projective measurements of the odd sign of a
   neighbouring exchange, preserving coherence inside the
   accepted subspace. Assume no free list between these tests.
3. A local two-arm meter preserving its phase through a block
   of lists. Its one arm picks up 1/512 radian whenever its home
   has the lower at list end. Only a final sum or difference
   is recorded. Require the sum and supply a fresh meter at
   the next named home.

The [release specification](../../../SPEC.md#release-and-detection)
gives the exchanges and charge outcomes. Repeatable sign
projection and this coherent coupling are extra apparatus.
The experiment establishes neither automatic assembly by the
primary pass nor a realization of these instruments by the
booked service. The new meter is used to prepare a signal.
It supplies no measurement of proper time.

## From sharp words to a recurring response

Within one positive triple use the alternating odd tests
in the plan. Each applies $(I-S)/2$ on the retained branch.
The signed determinant is common to both odd subspaces.
Direct multiplication on all six permutations puts the
successful vector within $10^{-14}$ of the vector with
entries $\pm1/6$ in permutation order. On two triples
the vector error is below $2\,10^{-14}$ and the probability
is $1/36$ up to rounding. The [colour frame](REPLAY.md)
maps this to the product of two normalized determinants
with overall amplitude $1/6$. Alone, it is a split input.

Let $U$ be the whole list and $Q$ the chosen home’s lower
projector. Put $V=\exp(iQ/512)U$. At the end of $n$ lists
subtract phase $\phi$ on arm one. Projecting the meter
onto the sum or difference gives the two operations

$$
 K_\pm=(U^n\pm e^{-i\phi} V^n)/2.
$$

They satisfy $K_+^*K_++K_-^*K_-=I$. Apply the 18 registered
sum operations in order without renormalizing. The stored
retained probabilities in hundred billionths include the
initial pair of triple tests. Differences give the probability
lost at each subsequent step.

**How the settings were chosen.** Compare the ordinary and
weakly coupled lists. For each of lines 0 and 2, find the
perturbed column with greatest overlap. Call the two signed
phase shifts $a,b$. Try $n$ nearest to $2\pi/|a-b|$ and
$\phi=na$ modulo a full turn. Doubling both repeatedly
approximately preserves both chosen components while other
phases separate. The chosen sites have high contrast in their
mean charge between the two lines. This explains the tuning.
All numbers below use the fixed [settings](PREPARE_PLAN.md)
and the full operators. The preparation never asks for an
eigenline label or for the answer at a later detector.

## After acceptance

Remove all three meters. Start each free series from the last
accepted sum. At the two registered windows, count the lower
on $2^{16}$ accepted copies for each of 256 consecutive stops
at each receiver. The [frequency reader](after.py) uses one
such series at a time. Find the largest nonconstant Fourier
bin and fit an offset, cosine and sine over that bin and
its neighbours. No expected frequency enters the fit.

| Offset | Starting lower seats | Accepted per million | Receiver seats | Fitted amplitudes | Lower score bound |
|---|---|---:|---|---|---:|
| 0 | 0,7,8 | 15.55 | 1 and 3 | .200 and .155 | .28664 |
| 0 | 3,4,8 | 23.54 | 1 and 3 | .089 and .069 | .28668 |
| 1 | 0,4,5 | 20.31 | 8 and 6 | .224 and .167 | .21031 |
| 1 | 0,4,8 | 14.60 | 8 and 6 | .162 and .121 | .21015 |

All 16 point estimates lie within .00005 of the corresponding
[02 difference](CLOCK.md). That agreement is descriptive.
The wider uncertainty intervals below determine resolution.

**Can a split explain the records?** On fresh copies ask the
[delayed layout question](STABILITY.md) and the two colour
balance questions with $2^{27}$ successes each. For layout
score $h$ use a coin of probability $(1+h)/2$. The lower
bounds in the table exceed .28622 or .20970 respectively.
There are zero balance failures. The two failure probabilities
round to zero in the generator because the error after sign
selection cannot grow under accepted contractions. Dividing
its norm bound by the minimum successful amplitude and squaring
still gives less than $10^{-20}$. The balance check here depends
on calibrated sign selection. It is not independent evidence
that the physical instrument achieves that precision.

Allow a failure probability of .01 per setting across 2,060
questions, with room in the bound for 4,096. With $L=\log(2\cdot4096/.01)$
use half width $\sqrt{L/(2N)}+10^{-6}$ for charge, and
$\sqrt{2L/N}+10^{-6}$ for the score. For the two zero counts
use $W\le2L/N+2\,10^{-7}<.0002$. Thus the simulated score
and balance pass the product exclusion on that trial model.
The [sampler](after.py) draws grouped failures by a negative
binomial until the specified number of successes, then
independent terminal counts. Probabilities are rounded to
tenths of a millionth for these questions. The two settings
represent about $1.05\,10^{14}$ attempts together. These
are simulations of count distributions, with no claim of
actually performing that many releases.

## What lasts without any further selection?

Independently power the OPH operators by squaring. The final
unnormalized vectors differ from the Collider calculation by
less than $2\,10^{-9}$. All 4,096 free charge rates agree
within $10^{-6}$. The two-line weight on the accepted
outputs exceeds .9997 in the calculation. Use the actual
amplitudes on the two trial columns to define a normalized
comparison on the corresponding exact lines. The pure-state
trace distance to it is below .018, with the following
numerical allowances.

* Allow $3\,10^{-12}$ per ordinary or perturbed list,
  $10^{-9}$ for the entire product evaluation and the sign
  error above. Successful blocks are contractions, so add
  $3\,10^{-12}$ times the number of lists divided by six
  to the other two allowances. Divide the total by a lower
  bound on the final norm. This bounds the sine of the
  angle between the exact and trial vectors by bounding
  the orthogonal error. The contribution is below .001.
* Add the square root of the weight outside the two trial
  lines and $10^{-6}$ for [column identification](CLOCK.md).
  Unitary free evolution preserves this distance for every
  subsequent list. This bound assumes the stated numerical
  tolerances and the calibrated operations. Drift of the
  instruments is outside the error model.

The comparison predicts a sinusoid with amplitude above .068
and angle between .79 and .87 per list. In nine consecutive
samples the phases cover a turn with no gap above .87.
The lower probability must therefore vary by at least
$2(.068)\cos(.87/2)-2(.018)>.08$ in **every** such window.
The arbitrary-age claim uses the exact line angle within
its bounds. Extrapolating one rounded phase indefinitely
would lose the timing.

**Interval from counts alone given the .018 remainder.**
Allow any sinusoid with amplitude up to a half, any origin
and either sign. Tile the entire range $[0,\pi]$ in 16,384
equal intervals of width $d$. Fit the three linear coefficients
at each midpoint on indices $j$ centred within the window.
The frequency discretization contributes at most
$d\sqrt{\mathrm{mean}(j^2)}/4$ in root mean square. Keep
every tile whose fitted residual could meet this allowance
plus .018 and the count half width. All surviving tiles lie
within [.787,.808] for offset zero and [.862,.873] for
offset one. The two bands are resolved independently of
the fitted point estimates.

## What breaks the preparation?

Recording which arm was used changes the sum operation to
the incoherent map $(U^n\rho U^{*n}+V^n\rho V^{*n})/4$.
Its overall acceptance is $1/(36\cdot2^{18})$ and the
conditional four-line weight stays below .002. Omitting
the coupling gives total acceptance below $10^{-13}$ and
halving it gives below $10^{-9}$ in the numerical replay.
One extra list in every block with unchanged analyser
phases still gives acceptance above 14 per million and
four-line weight above .999.

**2b · Physical interpretation.** The nine observers can prepare
and time a shared recurring signal under the stated instrument
assumptions. Its frequency depends on the electric setting.
The charged group is confined to this apparatus. Whether
it propagates as a stable object, its spin and exchange
statistics, and a relation between its internal period
and rest energy remain open.

After [replaying the clock](CLOCK.md) and [calibrating the
score](STABILITY.md), run

```sh
python -m model.candidate_laws.reciprocal_seam_v5.research.holography.singlet_clock.after
```
