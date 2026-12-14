# A lower bound from two sets of match records

**The same recorded trials require more than .26136 radians of positive accumulated action on the blind mixture.** No holder needs to read a phase. This strengthens the [final-return bound](return_cost.md) when the two stops are prefixes of one closed evolution.

[Calculation](mask_cost.py) · [Receipt](mask_cost.json) · [Independent native checks](test_mask_cost.py)

## 2a · Two stops without an intermediate mark

Use the same Level 4 path 291–290–481–483–480 and [simulated trials](return_cost.json). Prepare independent uniform colours at launch. Keep the five comparisons with those colours in path order, one for a match. Stop different copies after A or after BA. Keep the chart fixed. Write p and q for the 32 pattern distributions. The receipt gives their numerators over 3888.

The [native replay](test_contact_clock.py) includes every electric wait. An independent count treats each served pair as a fair choice between staying and exchanging. On this tree the initial and terminal words fix the net transfer across every cut. Each cut is served once, so this determines all actual moves. Identical colours just stay. This counting argument is restricted to these sharp trials.

Let V and TV be the two prefix unitaries of any proposed explanation on the same d = 243 words. Group matrix entries by the match pattern of input and output. Cauchy on each group yields

    |tr V|/d ≤ √p₃₁ = 2/3,
    |tr T|/d = |tr(V† TV)|/d ≤ Σⱼ √(pⱼ qⱼ) = 16/27 + 1/(9√2).

In fact only masks 1, 7, 25 and 31 occur at A. Their probabilities are (1,2,2,4)/9 and the corresponding BA probabilities are (9,16,16,32)/162. Hidden phase choices cannot evade either bound. The second estimate would fail if stopping at A changed the earlier evolution.

**An extra calibration.** Give independent uniform words at the beginning of each matching separately. Keep the number k of unlike active pairs. The native complete returns are 2⁻ᵏ on each matching, checked directly on all words. Averaging their square roots bounds each normalized trace modulus by (1+√2)²/9. This addition requires the independently launched second matching to implement the same T.

## Action from a trace

Use the same [positive-generator assumption](return_cost.md#from-a-return-to-a-minimum-action) after the common monochrome subtraction. Within either segment let C be the sum of the traces of its generators divided by d. If its normalized trace modulus is at most h, then

    C ≥ a − h √(a²+b²),
    t = π − 2 atan(.3),     a = (60+91t)/200,     b = .3t−1.

First, C bounds from above the mean terminal phase x written as exp(−ix) with 0 ≤ x < 2π. To see this even for noncommuting steps, interpolate each positive generator K by exp(−isK), 0 ≤ s ≤ 1. Take a smooth periodic function f(x) equal to x except near 2π, where it subtracts 2π times a smooth increasing step from zero to one. Choose the interval small enough to miss the finite terminal phases. Then f′ ≤ 1. Along the path G, the derivative of the sum of f on its phases is tr(K f′(G)), using the same phase convention for the spectral function. This follows by cyclicity on every Fourier power of G, then by smooth convergence. The trace is at most tr K by positivity. Integrate from the identity. This interpolation proves an inequality and requires no fractional visits.

Second, x ≥ a(1−cos x)+b sin x. The difference is zero at 0 and tangent to zero at t, where sin t = 60/109 and cos t = −91/109. Its second derivative there is positive. Its first derivative starts positive and has only two zeros in a period. Average the inequality and apply the modulus bound. The tangent was chosen for these two overlap sizes. The check rounds a down and √(a²+b²) up.

The [reference bound](blank_gain.md) gives W = (R+ψ)/2 ≥ (177/640) I/d. Unitary evolution preserves this inequality. Multiplying the sum of the two C bounds by 177/640 therefore bounds the mean accumulated action on W from below.

| Calibration | Action above | Conditional L/τ below |
|---|---:|---:|
| Two match tables | .26136 | .02111 |
| Each table within .001 total variation | .25111 | .02197 |
| Separate origin trials with exact word returns | .27883 | .01979 |

For total variation ε increase p₃₁ by ε for the first bound. On the support of p use the tangent plane of √(pq) with coefficients c = √(q/p)/2 and l = √(p/q)/2. The increase in the sum there is at most ε(max c−min c+max l), since the total p on that support cannot increase. Off it add √[ε(89/162+ε)] by Cauchy. This budget concerns true probability errors, including sampling and readout.

**Control.** A followed by its inverse and two idle visits have identical final matches. Retaining the first stop distinguishes them. For A and its inverse both normalized trace bounds are 2/3, so any positive implementation still costs more than .26 on W. The signed inverse after A cancels the action exactly. The sign assumption is essential.

## 2b · Scope of the length column

Assume the action is 2τ times the same energy change used in the [one-register exterior cap](outer_mass.md#how-much-energy-is-that). Only then must its product with L/τ be at most ln(2)/(40π). Using the [crossed echoes](../row_27/crossed_echo.md) additionally requires their placement, time calibration and overhead limits. The trials establish neither an absolute physical tick nor the cap. Arbitrary storage on each hop permits small L/τ in the echo comparison.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$p.mask_cost"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_mask_cost" "$p.test_return_cost"
~~~
