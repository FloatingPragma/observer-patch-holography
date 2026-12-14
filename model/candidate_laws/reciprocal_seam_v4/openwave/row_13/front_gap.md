# How far can an upper separate at the first eligible arrival?

**Observer 1557806203 can receive a neutral upper with five consecutive vacant holders between it and the other eight.** By count 13 this joint reading has probability above 110 per million N releases and 274 per million P releases for every input on the respective low pair. No observer monitors the flight. A separate calculation bounds how long the separation can be checked without resolving a path.

[One period later](delayed_gap.md) · [Bound and timing](front_gap.py) · [Observers and predictions](front_gap.json) · [Native checks](test_front_gap.py) · [Short opening](open_tail.md) · [Unfiltered preparation](free_pair_gap.md)

## 2a · Extend the same release

Use the [457-holder Level 202 path](../../research/tie_code/path.py), radius 7,904, release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. These are calculated follow-ups. The archive supplies the contacts and priorities. The preparations, repeated appointments and continuing record horizons are supplied.

Keep the [two mobile lines per inventory](../row_14/mobile_charge.md) on the last ten holders from 1557806147 through 1557806862 before A. Allow every mixture or superposition in that span. Add d vacancies before them. Park the companion one farther out, an upper on N or a lower on P. Keep faces parked and exterior zero. The new cuts start at 0 or −3 in thirds, respectively. Enrol all consecutive links on the d+10 holders. Repeat their priority layers, paying the electric price even on waits. Every holder counts continuing records from the matched release. Changing d changes the schedule and the parked boundary.

Number places **outward** here. Place 0 is 1557806147, place d is the receiver next to the parked companion. On a fresh copy stop at the first possible arrival. Require an occupied zero-charge upper at d and vacancies on the g places immediately behind it. Compare every miss as well. The eight other members may occupy any remaining places. The companion stays outside the test.

| Extra places d | Receiver | Stop | Gap g | Gap probability given arrival, at least | Joint floor per million N / P |
|---:|---:|---:|---:|---:|---:|
| 2 | 1557806156 | 5 | 1 | 1 | 4,700 / 11,700 |
| 6 | 1557806201 | 12 | 3 | 1 | 293 / 731 |
| 7 | 1557806203 | 13 | 5 | .75 | 110 / 274 |
| 8 | 1557806200 | 17 | 4 | .9375 | 68 / 171 |
| 16 | 1557804680 | 29 | 6 | .999 | .28 / .71 |

At d=446 the receiver is 1557807085. At count 1,521 the conditional probability of **101 vacancies** exceeds .999. The arrival rate itself has a factor 2⁻⁴⁴⁶. This last entry is a mathematical prediction for the finite chart, far below practical direct resolution. The receipt stores the conditional failure ceiling in trillionths. Divide each integer joint floor by 10¹²·2ᵈ to obtain a probability per original attempt.

## 1 · Remove the first upper in a comparison calculation

Let t₀=0 and tⱼ be the first appointment across j−1 to j after tⱼ₋₁. Each link recurs once per period T. The first outward contact at 0 has priority 45 before the inward 47. Thus only an upper originally at 0 can arrive at d by t_d. Missing any of the required transfers puts that arrival at least one period late. One count sooner, or with just the final transfer disabled while keeping its electric wait, the hit probability is zero.

On the original launch component with an upper at 0, replace it by a vacancy. Leave the amplitudes unnormalized. Evolve this smaller inventory freely on the **same** schedule. At every first appointment both places in this comparison are vacant. Indeed the next member cannot cross 0 to 1 before t₁+T, and induction gives the same delay on each succeeding link.

Reinsert the upper at d at the stop. The original amplitude on the terminal upper outcome is exactly this vector times ((1+i)/2)ᵈ. To prove it, keep only terms that can still reach the terminal receiver on time. The advancing upper has only one available onward appointment before its previous link is served again. Each required exchange with a vacancy contributes (1+i)/2 by the [registered turn](../../SPEC.md#the-local-comparison). Replacing the upper by a vacancy changes no cut or electric phase. Every other gate acts identically in the two calculations. This argument sums all alternatives of the other eight coherently. It inserts no physical filter at any visit.

Consequently the arrival probability is the initial edge-upper probability times 2⁻ᵈ. The [earlier two-link readings](open_tail.json) give lower bounds .0188 N and .0468 P on that initial probability. The test repeats the two-dimensional positive determinant check including the previous .000020 uncertainty per probe and a factor four to undo the two transfers. For the same launch subspaces and exact contacts the uncertainty scales with the arrival factor. Uncontrolled errors in preparing empty sites, enrolment or terminal reports would require separate allowances. At d=7, absolute errors below .000055 on both the joint rate and the blocked control distinguish the prediction on either inventory.

## 1 · Bound coherent motion of the followers

In the normalized calculation with the upper removed, let qⱼ be the probability that some occupied place is at or beyond j. At tⱼ it is zero. Use the upper bound 1 at j=0. Only the appointment on link j can change qⱼ. Immediately before that appointment write a=qⱼ and b=qⱼ₋₁. Then

    qⱼ after ≤ b                         if 2a ≥ b,
             ≤ b/2 + √[a(b−a)]          otherwise.

To see this, restrict to the invariant event that someone is at or beyond j−1. The part outside it cannot contribute. An empty tail can gain its first member only by exchange with the vacancy at j. The amplitude norm of this block is at most 1/√2. Indeed for electric detuning the transfer magnitude is (π/4)|sin w|/w with w≥π/4. The sinc decreases to π, and the envelope beyond π is smaller. Now take any unit output in the occupied tail and run the contact backwards. At most 1/√2 of its norm can be in the empty tail by the same exchange formula. Its overlap with the incident vector is bounded by √a cos θ + √(b−a) sin θ for 0≤θ≤π/4. Maximizing and squaring gives the bound, including constructive interference.

The bound increases in both arguments. After the h-th repeat of link j use its previous bound and the h-th bound at j−1, since 0 < tⱼ−tⱼ₋₁ ≤ T. The calculation rounds each square root upwards on a grid of 2⁻⁵¹². At t_d a failure of the g-place vacancy test has exactly probability q at j=d−g in the comparison. For d=7 the link at j=2 has had only one repeat. The bound there is 1/4.

**General finite extension.** On any longer path with the same outward priority at 0 and one appointment per link per period, the h-th repeat has qⱼ ≤ (4/5)ʲ 8ʰ⁻¹ for h≥1. For induction call the proposed bound B. The two arguments above are bounded by B/8 and 5B/4, giving B exactly. The initial zero and the j=0 bound start the induction. At the stop the link d−g has had at most g−1 repeats. Taking d=12g gives failure at most (8·(4/5)¹¹)ᵍ for g≥1. This proves that a growing gap is overwhelmingly likely **conditional on the earliest arrival** in that path family. It assumes no infinite path in the archive.

## 2a · A duration check and its limit

A successful terminal report also constrains a comparison at k counts earlier. For 2k<g ask only whether the last k+1 places contain exactly one upper and otherwise vacancies, followed inward by at least g−2k vacancies. Running any successful terminal word back k layers gives only words passing this test. The upper can move at most k links and the next member can approach by at most k. A coarse yes projection preserving all accepted alternatives can therefore be inserted without changing the joint success probability. This applies to several such stops by removing the latest inserted projection first. At d=7 the additional questions at counts 11 and 12 require respectively one and three vacancies beyond the allowed upper region. Resolving its exact position or the other labels is outside this argument.

These bounds exclude a strict size cap below the demonstrated separations on this release. They leave open a localized component with small tails, later return and the long-time fraction that escapes. The distance is along the enrolled path. There is no proper length calibration, conserved breakup energy, mass ordering or identification of a proton or neutron. The [scoped quartet](../row_04/SCOPE.md) uses another preparation.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_13
.venv/bin/python -B -m "$m.front_gap"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_front_gap"
~~~
