# Can one detector weigh the clock another detector sees?

**Yes for a transition between hand scores.** On an immediate return
from 0 to 1, the work probabilities give a dimensionless gap of
**0.1636271243** without the phase answers or a duration. On later
returns without intervening load turns, the phase answers alone give
the same angular frequency in radians per tick of 0. No initial hand
has a phase reference across the two scores. A local measurement
creates it during free repair.

**The unrestricted signal has more structure.** When turns are included,
a single damped oscillation fitted to the first four readings misses the
fifth. The independently inferred gap still predicts the full signal
through the actual port responses. The [calculation](return_clock.py)
and [receipt](return_clock.json) evaluate the finite instrument. The
numbers below are ensemble predictions, with no sampling error attached.

## 2a · How to make the two readings

Use the [vacancy and double preparation](RELEASE.md) with a vacancy at
0, double at 2 and one extra reserve half each at 0 and 1. Begin every
hand in level 3 except at 1, where an equal mixture of levels 3 and 4
removes the need to aim the initial polarization. Neither preparation
mixes the lower and upper blocks coherently. Release under all ordinary
offers.

Identify the same first question at 0 and 1, an accepted 0–1 load move
taking the vacancy to 1. This start has probability 0.04657193. On it
the single's hand arrives at 0. The ordinary work and phase instruments
act there. The upper input mixture remains uniform through the first
turn and the work filter. In the [native phase basis](../candidate.py)
the outcomes 0, 3 and 4 have probabilities 1/4, 1/4 and 1/2. The first
two leave the rays $(e_0\pm e_3)/\sqrt2$ at 0. The last leaves $e_4$.
Keep all three. A carrier made coherent by this detector is a possible
explanation of the whole clock.

1. **Work only.** Hide both phase labels. Take the returns on 0's next
   question with no intervening visit at 0. Other homes may act.
   At 1 count work outcome 3 among these returns. The probability is
   $f=0.600980154948$. At the initiating measurement a lower work answer
   has probability $b=0.133333333333$, the noise per wrong answer.
2. **Phase only.** Hide all work labels. Code each phase answer 0 as
   $+1$, 3 as $-1$, all others as zero. On the $n$th additional ready
   tick at 0, score the product of the two signs if the single first
   returns to 1 then, and zero otherwise. The denominator is every
   start, including the cancellations. Write $S_n$ for the mean score.
   Retain the whole sequence and also ask for the contributions with
   no earlier successful load turn at 0, with and without waits.

**2b · Clock and event matching.** The first and returning load events
are shared by 0 and 1. Subtract only ticks of 0. Match the cancellation,
if it occurs first, on 1 and 2's records. These are joint records after
delivery. The two observers' absolute counts need no synchronization.
No offer or turn is booked after release.

## Why the work answer suffices

With the initial phase answers withheld the populations of the upper
doublet and the ground level are in ratio $3:1$. On this return the lower
ground ray is fixed by port 1. The doublet remains in its block, and the
link phase preserves both probabilities. Let $p$ and $p_0$ be the ready
probabilities at the floor for the upper and ground scores. The relative
chance of passing the return filter is $p/p_0$. The partner's chance and
the competition with cancellation multiply both contributions equally.
Undoing the noisy work instrument therefore gives

$$
\frac{f-b}{1-2b-f}=3\frac p{p_0},\qquad
\delta=\log\frac{f-b}{3(1-2b-f)}=0.1636271243 .
$$

The [exponential rule](../SPEC.md) predicts that the same ratio of
probabilities sets the relative phase increment $-\delta$. For the
numerical prediction reconstruct the upper magnitude and phase from
$\delta$ and the lower response. Withhold the later phase comparisons.
The code checks the immediate return a second way by summing the two
input arms and every possible starting work, starting phase and
returning work answer through the executable detector.

There are two independent readouts here. The law ties them together by
design. In particular, a changed ready filter that removes just the
upper to ground phase increment leaves the entire work distribution
and return probabilities unchanged. At age two in the unrestricted
test the observed sign product would average $-0.00058546$ under
that control, compared with $-0.00594386$ on Duet.

## 1 · Sum all opportunities up to return or cancellation

After the first move all reserves are at the floor. The sole electric
edge has magnitude one. Face questions leave it unchanged. The only
affordable moves are reversal on 0–1 or cancellation on 1–2. Other
homes remain in the upper block until an exit. The
[reachability check](RELEASE.md#1--what-persists-until-the-phase-reading)
includes both outcomes. The carrier at 0 can still turn on a 0–1 hold
or either setting at 0–4 and 0–6.

Let $T=11/80$ be the chance of any question at 0, $x=0.65/60$,
$a=xp$ the weight of each oriented load with its other participant
ready, and $d=2xp^2$ the chance of strict cancellation. Write $R,W$
for the ready and wait amplitude matrices at 0, with $w_i=W_{ii}$.
Sum over proposals that neither cancel nor advance 0. On each matrix
element this multiplies by

$$
G_{ij}=\frac1{T+d-Tw_iw_j}.
$$

For the comparison excluding waits drop the last term in the denominator.
Let $X=R(G\odot\rho)R^\dagger$, where $\odot$ denotes elementwise
multiplication. The maps to the next tick of 0 are

$$
\text{continue}=(T-6a)X+a\sum_{U} UXU^\dagger,\qquad
\text{return}=aVXV^\dagger .
$$

The five $U$ are the positive port 1 hold and both signs at ports 0 and
5. The reverse $V$ includes the negative port 1 turn and the positive
incoming link at 1. Omitting the sum counts just the contribution of
histories without an intervening successful load turn. Cancellation
contributes $d\,\operatorname{tr}(G\odot\rho)$. The full maps sum to
unit probability. The continuation has a uniform chance to terminate
because $d>0$. Its geometric sum gives the exit probabilities over all ages.

## Which clocks survive the controls?

| Histories counted | Return probability per start | Change in inferred log odds from age 1 to 2 | Phase fit |
| --- | ---: | ---: | --- |
| No earlier load turn at 0 or wait at 0 | 0.112861 | 0.163627 | 0.163627 |
| No earlier load turn at 0, all waits | 0.123670 | 0.023428 | 0.163627 |
| All turns and waits | 0.324725 | 0.023227 | One damped sinusoid fails |

The first two return probabilities are contributions to the third. Full
cancellation before return has probability 0.675275. The last column
uses the first four mean products to recover $A,B$ in
$S_{n+2}=A S_{n+1}+B S_n$. For each comparison without turns only
the ground to upper coherence contributes. Each extra tick multiplies
that term by a fixed complex number of argument $\pm\delta$. Summing
waits changes its magnitude by a real factor. Hence the frequency
magnitude $\arccos[A/(2\sqrt{-B})]$ is fixed at all ages on the
principal branch. The sign and integer multiples of $2\pi$ are
unresolved by this fit alone. The work odds, in contrast, change
when waiting histories contribute.

The first-four fit agrees through age 40 to $10^{-12}$ in the two
restricted tests. On all histories the age-five residual is
$9.42\times10^{-7}$ and the largest later discrepancy through age 40 is
$3.41\times10^{-6}$. These differences are in calculated means. They
are too small to establish by counting a few returns. The port-dependent
prediction using the work estimate agrees in all 40 comparisons to
$10^{-12}$. The extra turns mix lower components, so the single-mode
test no longer isolates the original coherence.

### Recover the phase on all returns

There is a stronger check than fitting a damped sine. Keep the readiness
magnitudes, port turns, link and lower phase calibration. Treat the phase
advance of the upper block relative to the ground ray as an unknown
$-\theta$. The initial signed difference contains only coherence between
the two blocks. Every surviving operation preserves those blocks. At
age $n$ every contributing history therefore carries the same factor
$e^{-in\theta}$ in the upper to lower coherence. The remaining
coefficients can vary with age. Consequently

$$
S_n=A_n\cos(n\theta)+B_n\sin(n\theta).
$$

Compute $A_n,B_n$ by propagating the two quadratures with the relative
upper advance set to zero. This is a calculation of response coefficients,
with no extra physical rotation. It uses the magnitudes of the calibrated
filters, with no work outcome or conversion of a probability into a
frequency. Age one permits two angles modulo $2\pi$, 0.1636271243 and
2.9460087493. The second misses the age-two mean by 0.0117951. The
first predicts ages 3 through 40 within $10^{-12}$ and agrees with the
work-only estimate. The age split checks a finite model identity on
calculated probabilities. It supplies no statistical test on fresh
detector samples.

## Limits for OW-02, OW-03 and OW-30

The earlier [fixed-turn comparison](TICKS.md) supplied a phase reference
by hand. Here a free exchange starts a measurable correlation through
Duet's own detector. A transition of that detector can explain the
frequency. A [rest energy](../../../../paper/deriving_the_particle_zoo_from_observer_consistency.tex#L1395)
would have to belong to the independently identified moving excitation.
The [rest frequency theorem](../../../../Lean/Geometry/InternalClockRestFrequency.lean#L427)
assumes a positive mass, a frame and the relevant plane wave. A work
score measures the gap in the declared meter, with an explicit inverse
price unit. Identification with invariant mass, an independent 511 keV
calibration and a spatial dispersion test all remain open. The vacancy
travels on the opposite hand from this returning single. Neither hand
has been identified with the lasting reserve pulse.

[Changing the carrier and the endpoint work](CLOCK_CONTROL.md) leaves
the same frequency on the matched returns. The transition by itself
cannot measure the whole price transferred.
