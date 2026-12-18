# Do the other clocks agree with the pulse hand?

**2a · Independent readings.** The uniform angular mode of Arc supplies a second way to measure the change of rate proposed in the [pulse-clock construction](CLOCK_LIMIT.md). It uses opening positions and rates alone. Its log amplitude ratio agrees closely with the proposed variation. Its ordinary rotation angle advances almost uniformly instead. The private hand signs at individual homes distinguish these two standards. They favour the ordinary angle.

**2b · Proper time.** If the private hand is taken to have a constant frequency in proper time, the proposed logarithmic time fails that comparison on these intervals. The law advances this hand once per write by design. No result here forces a physical standard to have constant frequency in either time.

## Two readings from one free mode

Home 0 reconstructs the [three delivered Arc histories](transit.json) from the same 1,280-home preparations as the [transit test](TRANSIT.md). This is an exploratory comparison of existing records. No clock profile is used to acquire readings. The comparison uses every station and is available after delivery. The drive, chart and pin are supplied by the [Arc instrument](law.py).

Let v have entries proportional to the square root of each [lumped corner area](geometry.py), normalized to Euclidean length one. The weighted edge differences B satisfy Bv = 0. Thus v annihilates every signed load impulse and every edge recoil. The uniform coordinate has only the pin's restoring force, its own monitoring disturbances and the one initial impulse. For each integer age j form

    Qⱼ = vᵀ opening_pin[j+1]
    Pⱼ = vᵀ (rate[j] + rate[j+1])/2.

Brackets here are one-based active writes. These two readings use the same boundary position and the adjacent rates. This is a retrospective assignment to the boundary at j. It needs the next opening. The closing pin driving the proposed pulse hand does not enter. Both comparisons still share the wave and its excitation.

Write m for the pin coefficient and h for the drift coefficient. In the impulse response, after taking the mean over centered noises and thermal inputs, the uniform position satisfies

    x₀ = 0,    x₁ = hF,    xⱼ₊₁ − 2xⱼ + xⱼ₋₁ = −h²m²xⱼ,

where F is the uniform component of the first impulse. This follows by projecting the [three strokes](CONVERGENCE.md) onto v and eliminating the half-step rate. With θ = 2 asin(hm/2) and C = mhF/sin θ, the resulting mean readings are

    Qⱼ = C sin(jθ),     Pⱼ = C cos(θ/2) cos(jθ).

No fitted mode frequency or value of m is needed for the following readings. Use the quadrant Q > 0, −P > 0 and compare

    α = atan2(−P,Q),          L = log(−P/Q).

The finite half-step factor changes the angle slightly. It cancels exactly from increments of L in the mean response. In the cylinder limit the uniform frequency is 1/2 in optical units. After one antipodal time, jθ → (π+η)/2. Thus α approaches η/2, while L approaches log tan(η/2). The comparison of observed increments below uses the raw nonlinear ratios. It does not equate a ratio of noisy quantities with a ratio of expectations.

The two choices have simple operational rules. Count equal phase turns or count equal multiplications of a measured ratio. If a duration depends continuously on the ratio of two positive readings and is additive under composing multiplications, it must be a constant times the logarithm. The proof is the continuous additive equation after taking the logarithm of the argument. Requiring equal multiplications to represent equal durations is an extra premise. The same additivity applied to ordinary phase differences selects the other clock.

## A direct comparison with the predicted chirp

At ages 58, 64, 70, 76, 82, 88, 94 all three histories provide both quadratures in the chosen quadrant. On seed 1804 the six successive changes are

    Δα    0.18435   0.18436   0.18415   0.18484   0.18398   0.18481
    ΔL    0.66454   0.44966   0.38020   0.37580   0.42627   0.59499

Use the separately measured transit marker D to predict increments of log tan[π(j−D)/(2D)]. For the rate peak D = 51 the RMS discrepancies against ΔL are 0.00474, 0.00540 and 0.00501. For the position peak D = 54 they are 0.13888, 0.13832 and 0.13874. These values compare two calibrations of the ideal time profile. They do not establish that a finite delayed-product meter tracks the profile, or identify the common scale as proper.

## A separately actuated local transition

The [private hands](../SPEC.md) supply a different instrument. Condition on allocation and pointer readings and the resulting triggers, leaving the sign outcomes free. The sign source is independent and cannot affect the measured wave. Use all active signs at each home from write 58 through 94 except the first in that interval. A retained sign y = ±1 has a known reset at the preceding sign l and read at j. Include every gap. The actual sign law assigns probability

    p₀ = [1 + y cos((π/6)(j−l) + bπ/2)]/2

where b is home parity. A competing constant-frequency hand in clock X replaces (π/6)(j−l) by c(Xⱼ−Xₗ). Allow any c ≥ 0 up to π divided by the largest one-write change of X on the interval. This restriction excludes unresolved extra turns. Allow a separate scale per preparation. The competition keeps the trigger, sharp read and reset unchanged.

| Seed | Retained signs | Native log likelihood | Advantage over L, lower bound | Advantage over ideal D = 51, lower bound | Native minus fitted α |
| --- | ---: | ---: | ---: | ---: | ---: |
| 1804 | 2,252 | −890.76 | 97.82 | 95.97 | −0.51 |
| 2804 | 1,793 | −712.88 | 109.53 | 104.47 | −0.79 |
| 3804 | 1,452 | −585.06 | 59.27 | 59.95 | −0.11 |

All differences are in natural log units. The last column uses the best grid midpoint. For a certified inequality in real arithmetic divide the allowed c interval into 2,048 bins of width w. For each sign the probability anywhere in a bin is at most its midpoint value plus w|Xⱼ−Xₗ|/4, capped at one, by the cosine derivative bound. Sum the logs of those upper bounds, maximize over bins and subtract from the native log likelihood. The table rounds lower bounds down. The calculations use ordinary floating point. Allowing another 0.01 radian of phase error per read adds 0.005 to each probability bound before capping. The lower bounds against L still exceed 69, 86 and 42 respectively.

For fixed comparisons the conditional chance under **any** allowed competing scale that the log likelihood advantage over its whole family exceeds b is at most exp(−b). Indeed the event requires the native likelihood divided by the true competing likelihood to exceed exp(b), and this ratio has expectation at most one. This uses independence of the fresh sign draws after each reset. Do not condition on the commitment hashes that already bind the signs. Nor does the bound correct for exploratory choice of measurements across the wider research program. The measured result opposes a constant sign-hand frequency in L. It leaves a programmed change of that frequency, drift in other detectors and clocks with extra uncounted turns open.

## Where the physical inference stops

The [common scalar calibration proposition](../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L1989) needs invariance of matched gains after changing centre, dilation invariance of ordered scalar pairs and a single local clock and length normalization. The uniform mode is a collective reading. The identity between its log ratio and the ideal central clock supplies none of the comparisons between independently transported standards. The private phase has its own independently measured statistics, but its calibration in the law uses the same number of writes at every home.

Concretely, assigning a positive lapse a(η) gives dτ = a(η)dη. Every observed phase ψ can still be reproduced with local frequency ψ′(η)/a(η). Changing a and all those frequencies together leaves every phase comparison unchanged. A conformally coupled scalar permits the corresponding rescaling of unknown detector gains. Agreement of the log ratio with a delayed self-response therefore establishes a candidate operational rate on the supplied instrument. A second physically stable frequency used before and after transport, with the same response convention and a check on acceleration, would restrict that freedom. The [held neighbouring echoes](CLOCK_LIMIT.md#a-wrong-delay-that-passes-the-central-test) would then test the geometry independently of the hand construction.

## Reproduce the comparison

From the repository root run the following Python code. The receiver validates the committed active sign array while assembling the pointer columns. Only active rows are used.

```python
import numpy as np
from model.candidate_laws.unison.round_screen import geometry, receive


def scores(signs, clock, extra=0.0):
    y, axis, left, right = signs.T
    delta = clock[right] - clock[left]
    width = np.pi / np.diff(clock).max() / 2048
    assert np.all(np.diff(clock) > 0)

    def prob(angle):
        return (1 + y * np.cos(angle + axis * np.pi / 2)) / 2

    native = np.log(prob(np.pi * (right - left) / 6)).sum()
    best = upper = -np.inf
    for mid in np.split(np.arange(2048) + 0.5, 32):
        p = prob(mid[:, None] * width * delta)
        best = max(best, np.log(p).sum(axis=1).max())
        u = np.minimum(1, p + width * abs(delta) / 4 + extra / 2)
        upper = max(upper, np.log(u).sum(axis=1).max())
    return native, native - best, native - upper


for seed in (1804, 2804, 3804):
    log, tape, receipt = receive.load(seed)
    v = np.sqrt(geometry.chart(log["faces"]).area)
    v /= np.linalg.norm(v)
    age = np.arange(58, 95)
    rate = tape["rate"][:, :, 1] @ v
    q = tape["rate"][age, :, 0] @ v
    p = (rate[age - 1] + rate[age]) / 2
    assert np.all(q > 0) and np.all(p < 0)
    angle = np.arctan2(-p, q)
    ratio = np.log(-p / q)
    with np.load(receive.ROOT / str(seed) / "versions.npz") as book:
        hands = book["hand"][57:94]
    rows = []
    for i, home in enumerate(hands.T):
        ids = np.flatnonzero(home)
        rows.extend((home[j], i % 2, l, j) for l, j in zip(ids, ids[1:]))
    signs = np.array(rows)
    print(seed, len(rows), receipt["active_sha256"])
    for clock in (angle, ratio):
        print(np.diff(clock[::6]), scores(signs, clock))
    print(scores(signs, ratio, 0.01))
    for D in (51, 54):
        ideal = np.log(np.tan(np.pi * (age - D) / (2 * D)))
        error = np.diff((ratio - ideal)[::6])
        print(D, np.sqrt(np.mean(error**2)), scores(signs, ideal))
```
