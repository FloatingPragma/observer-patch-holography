# Can the observers separate five overlapping replies?

**Yes, on five specified faces.** Observers 676 and 699 can recover the signed reply at every resolved step and predict a separate directional reading by 697. Three simultaneous replies can imitate a single delayed mirror on the [previous six readings](optical_control.md). A new seam distinguishes them. Removing one spring breaks the prediction at 697.

[Replay](aperture_paths.py) · [Exact readings and error gains](aperture_paths.json) · [Direct four-arm and inverse checks](test_aperture_paths.py)

## 2a · One launch and three records

Use the Level 3 [free field](front_ruler.md), release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `3d219cfc680b34b9ac5a66d3b6e870b5d0a23f1e7370322791dee0dac3801135`. Simulated follow-up on the archived chart with matter held, c5 reference, raw flux P on 251 and oriented potential differences in units divided by √18. Observer 676 launches ±.1 at 251. Use (on₊ − on₋ − off₊ + off₋)/.2 with all writers enabled or all disabled. Average all trials on fresh copies at each stop. Each observer counts its own continuing records with supplied launch alignment and one record per field step.

* 676 reads P and two additional differences W = q₂₃₄ − q₂₅₁ and V = q₂₄₈ − q₂₅₁ on 928 and 929.
* 699 reads X = q₂₅₇ − q₂₅₁ on 959 and Y = q₂₃₆ − q₂₅₁ on 956.
* 697 independently reads E = q₂₃₂ − q₂₅₇ on 957. Hold out this entire time series. It tests which side of the crossing the signal favours.

Let mⱼ(n) denote the signed contrast of potential added on face j after step n. Initially all zero. No gain, wait or independence between the five writers is needed for the inverse. The field outside these writes must obey the calibrated linear step, and the same transfers and sampling must apply in all trials. The inverse recovers **net writes**, including feedback and any cancellations.

## A causal inverse

At each n from 1 onward recover

    (a,b,c,d,e) = (m₂₅₇(n), m₂₅₅(n−1)/9, m₂₅₆(n−1)/9, m₂₃₄(n), m₂₄₈(n)).

Subtract contributions of previously recovered writes by their unit impulse responses. Keep X,W,V,E at n and P,Y at n+1. No later input enters the following residuals.

    X = a+b+c,        W = d,          V = e,
    3P = X+c+d+2e,    9Y = b−c−2e,   E = b−X.

Each path of length one into a unit-area face gives 1/9 in potential. Only 255 and 256 of the delayed columns reach 257 in one step. Of these only 255 also reaches 232. For the difference Y, the two-step path excess from 255 and 256 is +1 and −1 respectively. The nearer 257 and 234 reach both 236 and 251 equally. Face 248 reaches 251 by two edges, missing 236. This gives the −2e term. The exact local impulse checks use the full chart including its unequal areas.

Thus c = 3P−X−W−2V, b = 9Y+c+2V and a = X−b−c. The predictions at 697 use E = b−X plus earlier contributions. Induction recovers arbitrary histories on these five supports up to those lags. This is also the maximum **number** of independent arbitrary write sequences recoverable with bounded lag from these five input readings. In T steps six writers with free real signed values would supply 6T unknowns, against at most 5(T+constant) linear measurements. Fixed onset restrictions remove only finitely many unknowns. The count does not select the five faces or cover every choice of five.

## An ambiguous return and a timed check

Each supplied controller adds its raw flux times a gain to its own potential, using the reading from the stated number of steps earlier. These feedback operations can do work. For the three replies use 257 with wait 2 and gain −2/81, 255 prompt with gain 1, and 256 prompt with gain 1/2. For a rival use 234 alone with wait 2 and gain 1/81. For the five use all four plus 248 with wait 2 and gain 1/162.

The earlier aligned readings vanish. At n = 3 the table uses **units of 1/243**.

| Writers | X | W | V | 3P₄ | 9Y₄ | Recovered (a,b,c,d,e) | Predicted E₃ | Measured E₃ |
|---|---:|---:|---:|---:|---:|---|---:|---:|
| Three | 0 | 0 | 0 | 1 | 0 | −2,1,1,0,0 | 1 | 1 |
| One | 0 | 1 | 0 | 1 | 0 | 0,0,0,1,0 | 0 | 0 |
| Five | 0 | 1 | 1 | 4 | −2 | −2,1,1,1,1 | 1 | 1 |
| Three, spring 888 removed | 0 | 0 | 0 | 1 | −1 | −1,0,1,0,0 | 0 | 1 |

The five replies reach the same first flux return at count four. The pulse can first reach 257, 234 and 248 at count one, where their first resolved replies are at three. The first two-way paths to 255 and 256 need four counts and their inferred writes are at two. Thus even a complete cancellation in X leaves measurable evidence of **two extra counts at the nearer faces** and prompt replies at the farther ones. Earlier activity below resolution, extra incident signals or insensitivity of a controller can change the explanation of that latency. In the changed-link control the receiver uses the old calibration. The missing 232–236 route changes Y without changing E. The independently measured E rejects that reconstruction.

## Errors and shared interpretation

For the six recovered groups through count seven, the largest absolute row sum of the inverse is below or equal to 222. For the predicted E it is at most 43. The replay sums exact absolute impulse coefficients and checks the resulting bounds against a separate matrix inversion. Absolute error 10⁻⁸ per raw mean gives at most 2 × 10⁻⁷ per contrast, hence less than .00005 per normalized write and .00001 in the E comparison including its own uncertainty. Multiply the write error by nine for unscaled b,c tap estimates. These are resolution requirements at fixed transfer calibration. No uniform late error bound is asserted.

Tests on both [dipole preparations](front_ruler.md#a-source-the-same-observer-resolves) recover the same signed responses. With feedback disabled the squared mean displacement on 236 against 232 at three still changes from (84/243)² to (88/243)² after averaging out the launch sign at each fixed dipole sign. The unchanged responses follow from linearity. The independent reading checks the pathway on the same chart. For **2b** the observers still need a physical clock calibration, a sky bearing, and a source-dependent change of the identified light signal to infer a gravitational delay or bend.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_27
.venv/bin/python -B -m "$p.aperture_paths"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_aperture_paths"
~~~
