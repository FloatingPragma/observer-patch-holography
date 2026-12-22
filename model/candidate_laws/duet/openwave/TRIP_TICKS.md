# Can a local clock tell how long the traveller was away?

**Two histories give the same ready and wait totals at every home
and at every price. The returning vacancy carries six ticks in one
and seven in the other.** Both of its calibrated frequencies give
this answer. On the part of the trip when the vacancy is away,
the late version has three ready marks and the home has two.
This persists when both pay the same price throughout that interval.

[Calculation](trip_ticks.py) · [Receipt](trip_ticks.json) ·
[Clock calibration](DUAL_CLOCK.md). From the repository root run
`python -B -m model.candidate_laws.duet.openwave.trip_ticks`.
These are predictions for selected histories of the free process.
The required events are extremely rare.

## 1 · Match the payments and the questions

Use the [two-frequency opening](DUAL_CLOCK.md#2a--read-two-phases-through-a-single-detector)
at 0 and 1. The vacancy starts at 0. The double at 2 waits outside
the experiment until the final detector. In each panel match eight
questions in their order at 0. For load questions the partners are
0 and 1. Both answer ready except on the two skipped questions.
On each skip 0 waits. Home 1 answers ready on the early skip and
waits on the late skip in one arm. In the other it swaps these two
answers. All other recorded settings and payments coincide.

| Question | Lender 1 | Lender 4 |
|---:|---|---|
| 1 | Hold at 0 | Lend half to 0 |
| 2 | Lend half to 0 | Hold at 0 |
| 3 | Early skip | Early skip |
| 4 | Return the loan | Depart for 1 |
| 5 | Depart for 1 | Late skip |
| 6 | Late skip | Hold at 1 |
| 7 | Hold at 1 | Return to 0 |
| 8 | Return to 0 | Return the loan |

Lending and repayment are reserve comparisons. Use load setting
0 to hold at 0, skip or return and 1 to depart or hold at 1. On
each passage the new single gives phase tag 4 with certainty. Sum
its work answers. After question 8 the loads, reserves and edges
are restored. Home 1 again carries the upper reference ray.

With lender 1, both skips at 1 have price 3. Both homes have price
3 from just after departure through the return question. With
lender 4, home 1 stays at 3.5 and home 0 pays 3 while the sign is
away. Each panel matches the full histogram of answers by home and
price. It does **not** match the probability of the eight answers.
With lender 1 the early and late probabilities given proposals are
.000092894 and .000025921. The order of the waits is observable.

## 2a · Read the two frequencies at 1

Apply the [five detector questions](DUAL_CLOCK.md#what-happens-next)
after the eight. Use all opening attempts, with zero for a miss.
Remove only the probability of the requested settings on the
pending participants. The same nine joint rates recover three
populations and three complex coherences. Their trace includes the
success probability. Keep eleven other rates for prediction in
each arm. No division by a separate success rate at each setting
enters the inversion.

The four successful load turns on the vacancy cancel and preserve
each score space. The skipped questions and reserve exchanges have
no port turn. A ready answer at the current holder adds phase
$-g/16$ relative to the ground at score $g$. A wait changes only
amplitudes. Remove the opening phases and the single upper link
angle $+5/18$ as in the calibration.

| Extra ready answer at 1 | Lower angle | Upper angle | Ticks from before 1 through 8 | Ticks while away |
|---|---:|---:|---:|---:|
| Early | −.375000 | −.981763 | 6 | 2 |
| Late | −.437500 | −1.145390 | 7 | 3 |

The angles agree across lenders. The [two-frequency implication](../../../../Lean/ObserverPatchHolography/EinsteinBranch/TwoFrequencyClock.lean#L63)
uses the exact gaps $1/16$ and $(3+\sqrt5)/32$, unit normalized
visibilities and a common real time on the matched support. With
the calibrated references and no additional phase it fixes the
whole duration, even for a proposed distribution of times with the
stated support. To assign a duration to the excursion also use
additivity and four ready ticks outside the interval. Count from
**just after departure through return**, questions 6–8 or 5–7.
The departure tick belongs to the preceding interval.

For example, with port 5 and choice 0 take phase answer 3 at 1
given work answer 1. This tag was withheld. Replace the predicted
time by the other time while keeping that arm's inferred populations.

| Lender | Extra ready | Predicted and read | Other time | Joint probability per opening |
|---:|---|---:|---:|---:|
| 1 | Early | .062419 | .071056 | $9.99\,10^{-29}$ |
| 1 | Late | .160808 | .148337 | $5.62\,10^{-29}$ |
| 4 | Early | .083049 | .093650 | $1.46\,10^{-28}$ |
| 4 | Late | .160808 | .148337 | $1.09\,10^{-28}$ |

All 44 held joint rates agree to relative tolerance $2\,10^{-9}$.
The attenuation is stronger than in the calibration. The smallest
recovered $2|\rho_{j0}|$ here exceeds $10^{-5}$. At absolute input
errors $5\,10^{-16}$ in proposal-adjusted probabilities, the
[calibration bound](DUAL_CLOCK.md#finite-errors-and-late-returns)
gives coordinate error below $1.91\,10^{-9}$, hence argument
error below .00028 radians per complex reading at that contrast.
This is a conditional precision requirement. No such sampling
precision is available. Finite errors alone cannot exclude
arbitrarily late phase recurrences.

## 2b · A test of a common conversion to proper time

Suppose a ready or waiting answer at price $Q$ contributes $r_Q$
or $w_Q$ to elapsed time at either home and on the travelling sign.
The sign counts the holder's answer before each update. In the
equal-price panel the difference of the two whole readings gives

$$r_3-w_3=7-6=1.$$

While the vacancy is away in the late arm, it receives three ready
answers. Home 0 receives one wait and two ready answers. The
traveller therefore exceeds home by exactly that same difference.
Even absolute errors below half a tick in each whole time leave
the sign of the difference fixed.

In fact suppose also that all contributions are nonnegative, with
an optional constant duration $h$ per handoff on the traveller.
The second panel gives $r_{3.5}-w_{3.5}=1$. Counting the holder's
answers in the late arms gives

$$
 3r_3+3r_{3.5}+r_4+w_4+2h=7,\qquad
 4r_{3.5}+3r_4+w_4+2h=7.
$$

Eliminating the three ready rates gives
$9w_3+5w_{3.5}+2w_4+4h=0$. Every wait and handoff has zero duration
in this class and all three ready rates are one.

For a flat inertial home, a returning timelike traveller reaching
distance $R$ obeys [the finite return bound](https://github.com/FloatingPragma/observer-patch-holography/blob/f74689009/model/candidate_laws/unison_thread/seat_twin/Twin.lean#L22)
$\tau^2+4R^2\le D^2$ with $c=1$, where $D$ is home duration.
The early arm forces $R=0$. The late arm violates the bound even
there. Independent relative tolerances on 3 and 2 would have to
reach at least one fifth for the intervals to touch.

**OW-03, OW-21 and OW-30.** This excludes a common additive clock
conversion with those flat return assumptions. No physical range
was measured. Different calibrations for home and traveller,
history-dependent delays, a noninertial home or a curved geometry
remain possible. A coherent opening, independently calibrated gaps
and a destructive detector still enter. Rest energy, a free rigid
frequency and spatial dispersion remain open.
