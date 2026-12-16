# What sign should the three chord comparisons have?

A conditional target for a joint experiment. The [paired survey](screen_curvature.md)
supplies a flat reference. The source example below supplies two possible
entropy readings. Neither identifies a common event, rest ball, radius, clock
or physical area coefficient across those experiments.

[Calculation](entropy_chords.py) · [Targets](entropy_chords.json) · [Tests](test_entropy_chords.py)

## 2a · Which entropy changes?

For the source use the separate Level 202 registration of
`20261203-electric-seams-v1`, campaign `20261213-v4-r13952-01`, seed
2026120202, shot 0, manifest SHA-256
`da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`.
Consider the six-slot follow-up with three neutral uppers among vacancies.
For example, at Level 202 entry 1235 the middle pair 3,4 is
1370899716,1370899719. Positions 1,2,5 are 1370901816,1370901768,1370899718.
Use high minus low on the supplied stationary arms. Let c be the middle odd
probability change and b the odd change on either crossing. On fresh trials
just before contacts 23 and 45, sender 2 swaps in a known 4 or vacancy.
Difference the receiver's 4 rates between these choices and then between
arms. Assume the resulting contrasts at 1 after two local counts and 5 after
three obey the following calibration, including waits.

    x = 6c−4b,   y = (88c−41b)/16
    c = (64y−41x)/106,   b = (48y−44x)/53.

For equal switch work (2b=c) and fixed crossing price (b=0), (x,y)/c is
(4,135/32) and (6,11/2) respectively. Both recover c=1/2048 in the
[exact check](test_entropy_chords.py). These are conditional input
contrasts. The intervention changes the contact, so entropy needs separate
copies. No archive data or signal calibration is inferred by this inversion.

At p± = .30 ± c/2, binary entropy gains ΔH = 0.000413719702389 nats.
For 14 even and 6 odd completions the uniform reference gives p★=.30 and
the modular change g=c ln(7/3)=0.000413719658392. The gain exceeds g by
4.40×10⁻¹¹. Splitting the outcomes into (.2,.6−p,p,.2) exchanges two
probabilities between arms, giving **exactly zero** gain. At a held
reference .25 the refined slope is ln(1.4) per unit p. The zero depends
on the reference. Completion counts alone establish no proper area.

## A control at equal mean active energy

Keep the same reference and set C = 1/2048. The mean active exchange
cost per count changes by π(c+2b)/4. One source hypothesis uses the
binary modular change, proportional to c. A rival uses the change in
that mean cost. Normalize both predictions on F. The common coefficient
and reference must stay fixed. All settings use independent copies.

| Preparation | c/C | b/C | x/C | y/C | Central prediction | Mean cost prediction |
|---|---:|---:|---:|---:|---:|---:|
| F, fixed crossing | 1 | 0 | 6 | 11/2 | 1 | 1 |
| R, crossing only | 0 | 1/2 | −2 | −41/32 | 0 | 1 |
| Equal switch work | 1 | 1/2 | 4 | 135/32 | 1 | 2 |
| Zero four-count contrast | 1 | 32/21 | −2/21 | 67/42 | 1 | 85/21 |

F and R have the same mean increment π/8192 per active count. Under a
linear central response R gives zero. Under a response to that cost alone
R repeats F. Holding out the last two arms gives a separate check for
**any** linear combination of c and b. For the same signed geometric
reading T they must give T(F)+T(R) and T(F)+(64/21)T(R). The fourth
arm has 4c−21b/8 = 0. Retain x and y even if this other detector sees
no change. These tests assume a common response to the source and
control of any work due to switching, confinement or readout. They do
not identify the total energy that gravitates. A one-sided entropy
inequality alone cannot require zero response at zero gain.

## 2b · A finite rejection test

Require a common fixed proper volume, the same register, η>0, and an
independent physical ceiling for S+ηA. With low-arm reserve d₀ and
high-arm excess at most d₁, the [finite sign inequality](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex) in the section on why the geometric response is required
gives η(A₋−A₊) ≥ ΔH−d₀−d₁
([Lean finite_gap](../../../reciprocal_seam/openwave/row_26/vacuum_release/resonant/modular/capacity/Ceiling.lean)).
Saturation at the midpoint does **not** set d₀ to zero. With counting
uncertainty use a lower bound for ΔH.

Write [Q]=(Q_XY+Q_XZ)/3+Q_YZ for the three perpendicular planes in the
[geodesic comparison](screen_curvature.md). Take the flat blank at the
midpoint. For either displaced arm the unmatched station motion contributes
nonnegative Euclidean squares to L and J. With total error e per squared
chord including geometric remainders, r⁴k ≤ 3(J+21e)/2 and
r⁴k ≥ −3(L+6e). If A₋−A₊ differs from
(4π/15)r⁴[k₊−k₋] by at most an independent e_A, these bounds imply

    η ([J₊] + 2[L₋] + 55e) ≥ (5/2π)(ΔH−d₀−d₁−η e_A).

The coefficient is (21+2·6)·5/3. With all allowances zero the binary
floor is **+0.000329227678449**. Edge errors alone erase separation from
zero at ηe=0.000005985957790. A violation rejects the joint assumptions.
Positive drift can pass this one-sided test, so passing cannot establish
curvature. If the low arm itself is the exact flat blank, omit 2[L₋]
and replace 55 by 35. The refined gain forces no strict sign.

## Two-sided derivative check

Only under differentiable fixed-volume saturation at p★
([Lean](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/StationarityReadout.lean))
use δ=c d/dp there. The [motion cancellation](ScreenCurvature.lean) gives,
at leading order,

    η[δJ] = 5g/(2π) = +0.000329227643437
    η[δL] = −5g/(4π) = −0.000164613821719.

Allow η times 35e and 10e respectively for errors in the **scaled slopes**,
plus 5ηe_A/(2π) and 5ηe_A/(4π) for the independent area slope remainder.
The refined target at .30 is zero in both. The two registers therefore
give distinguishable predictions if all other premises and resolution
hold on one apparatus. No absolute η or gravitational response is fitted.
