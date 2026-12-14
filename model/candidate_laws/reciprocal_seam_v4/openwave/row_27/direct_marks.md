# Can the clocks test direct travel without a mirror?

**Yes. On two sets of four stations, independent experiments give three counts along each side and six across each diagonal.** The train of marks rules out interpreting these arrivals as unobstructed straight flights in a common static flat geometry, even with fixed station delays. No two clocks need start together or even advance uniformly. Routing delays can still account for these timings.

**One receiver also resolves a source change on the same trials.** Observer 73 recovers the slope of the entropy of eight faces from three local square readings. Reversing the correlation of two impulses changes the slope by .06038 nats. The signed transfer of each mark remains identical. The experiment tests two parts of the [Einstein premises](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L274-L292) on the same preparation.

**2a and 2b.** The field response and the comparison of reception times test different claims. The [comoving interpretation](../row_28/comoving_marks.md) also yields a conditional bound on expansion.

[Two frequencies on the same trials](marked_clock.md) check the directional aperture and distinguish changes of propagation from an overall clock shift.

[Pulse records](direct_marks.json) · [Calculation](direct_marks.py) · [Independent checks](test_direct_marks.py) · [Earlier reflection ambiguity](four_clocks.md)

## The field experiment

Repeat the Level 3 follow-up, release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `3d219cfc680b34b9ac5a66d3b6e870b5d0a23f1e7370322791dee0dac3801135`. Use the [registered field propagation](triangle_echo.md#one-clock-three-readings) with matter held. No reflector, turn or intermediate reading enters. Each clock counts continuing records with the supplied release alignment and horizon. Terminal measurements use fresh copies of the same preparation and schedule.

| Trial | A, observer / face | B | C | D | Smallest first signed response |
|---|---|---|---|---|---:|
| Near the source | 73 / 36 | 148 / 59 | 213 / 82 | 193 / 71 | .00000981077 |
| Farther control | 661 / 243 | 673 / 248 | 706 / 260 | 905 / 324 | .00004864747 |

The sets were selected by inspecting the chart for four successive three-contact routes closing a loop, with opposite faces six contacts apart. Near and far refer to the contact routes to the [two dipoles](../row_26/flux_pair.md). This is a deliberate stress test. No distance, bearing, mass or statistical prevalence follows from that selection.

Each station adds ±.1 to its own face potential after counts 0, 3, 5, 6, 9, 10, 12, 15, 18, 20, 21, 24, 25 and 27. Give these 56 marks separate balanced orthogonal sign patterns over 64 runs. At every stop through count 33 the receiver reads its raw face flux. Average against each pattern and divide by .1. Linearity isolates that mark even with all the other signals still present. The checks separately propagate a single impulse with exact rational weights.

For every send at local index n the first signed mean above .000005 occurs at the other station's n+3 along AB, BC, CD or DA and n+6 along AC or BD, in either direction. Before that, the coefficient is exactly zero. Errors up to .0000001 per raw mean give at most .000001 in a signed response. These are tolerances on simulated ensemble comparisons. There is no claim about resolving the first arrival of a single quantum.

## Compare intervals without synchronizing clocks

Test a static optical interpretation. Let tᵢ(n) be **any increasing** assignment of local record boundaries to the comparison time of this interpretation, consistent across the repeated copies. This variable is eliminated below. Require that launch at tᵢ(n) and first reception at j in bin n+d imply

    tⱼ(n+d−1) < tᵢ(n) + Lᵢⱼ(n) ≤ tⱼ(n+d).

L includes propagation and apparatus delay. The premise identifies the measured mark with a travel time and requires launch at its stated boundary. It can fail for field interference, unresolved precursors or intermediate sampling. Allow each Lᵢⱼ(n) to differ from a fixed positive value Lᵢⱼ by a fraction up to ε. Write Sᵢⱼ for the mean of Lᵢⱼ and Lⱼᵢ.

At **each** vertex i compare its interval Δᵢ=tᵢ(30)−tᵢ(0).

* Choose an incident side. Use the upper inequalities on ten alternating sends from its endpoints at 0,3,…,27. The intermediate clock boundaries cancel. This gives Δᵢ ≥ 10(1−ε) S_side.
* Choose the diagonal at i. Use the lower inequalities on six alternating sends at 0,5,…,25. This gives Δᵢ < 6(1+ε) S_diagonal.

These are sums of inequalities for separate marks. No receiver is asked to reflect or even to wait for the previous mark. In particular, the trial at 5 is launched before the first six-count signal registers.

Each side is therefore shorter than **each** diagonal times c=3(1+ε)/[5(1−ε)]. For straight travel in any flat dimension, including fixed nonnegative delays at the emitting and receiving stations, the [four-point inequality](four_clocks.md#allow-a-separate-delay-at-each-reflector) requires

    S_AC S_BD ≤ S_AB S_CD + S_AD S_BC < 2c² S_AC S_BD.

This is impossible for ε ≤ (5−3√2)/(5+3√2), about **8.19%**. The side and diagonal coefficients use the same clock at each vertex. Changing its epoch, unit or tick-to-tick duration cannot remove the contradiction. A fixed emission time and a fixed receiver latency in comparison units can be included as station delays. The test does not cover arbitrary changes in launch timing, a different clock map for every sign arm, or arbitrary route delays.

## Can a round optical surface explain it?

For ε=0, even a round surface with shortest-arc propagation would need a large angular extent. If **both** diagonal arcs were at most 1.95 radians, replacing each length by its Euclidean chord would retain at least sin(.975)/.975 of each diagonal. The same holds after adding the fixed nonnegative station delays. Side lengths can only shrink. This contradicts the four-point inequality, since [sin(.975)/.975]² > 2(.6)². No radius or common tick conversion was used.

Without endpoint delays the shorter diagonal must subtend more than 2.396 radians. For half its angle z each side chord divided by the shorter diagonal chord is less than sin(.6z)/sin z. This ratio increases up to π/2 because z cot z decreases there. Its square is below 1/2 even at z=1.198. The second diagonal chord is at least as long as the first.

Two synthetic controls reproduce **all the first bins** with identical clocks for convenience.

* A round optical surface of radius 1.8 has four stations at successive quarter turns of longitude and common unit-vector height .05. Shortest arcs have lengths 1.8 acos(.05²) and 1.8 acos(2·.05²−1). Their first bins are 3 and 6.
* A flat square of side 2.7 with travel confined to its perimeter gives lengths 2.7 and 5.4. Unobstructed diagonal travel would instead give bin 4. On the registered chart the first coefficients themselves follow from contact paths. A failure of direct travel is therefore a live alternative to curvature.

These controls cover timings only. Neither identifies a gravitational source or reproduces all the amplitudes by geometry alone.

## Recover the source on one of those clocks

Prepare the two [flux impulses](../row_26/flux_pair.md) on seams 123 and 171 with hidden common sign. Take the source reading on the near group. At 73 compare the mean squared raw flux on face 36 to that on a copy with the same trains and no source. Average over all tag arms. For the two individual unit impulses calibrate raw flux responses uₙ and vₙ at count n. If a, b, c denote the second moments of x, y and their product as in the launch test, the measured excess is

    Bₙ = uₙ² a + vₙ² b + 2uₙ vₙ c.

The cross term with any tag averages away. Vacuum fluctuations cancel in the subtraction for these displacement trials. This is the expectation of the square, distinct from squaring an averaged field. The modal check converts centred flux back to raw flux at each stop. The launch entropy measurement refers to the preparation **before** the tags.

Among triples through count 30 we chose 23, 28, 30 by inspecting the response to the two single impulses and minimizing the sum of absolute weights for the eight-face slope. The three equations give the three moments. The independently calibrated [vacuum modular coefficients](../row_26/flux_pair.json) then give the derivative with respect to admixture at zero,

    S′₈ ≈ −47.89532 B₂₃ + 586.80643 B₂₈ + 94.43297 B₃₀.

| Preparation | B₂₃ | B₂₈ | B₃₀ | S′₈ in nats |
|---|---:|---:|---:|---:|
| Same signs | .435042 | .000977 | .281990 | 6.365698 |
| Opposite signs | .260323 | .021782 | .063451 | 6.305316 |
| Independent signs | .347682 | .011379 | .172720 | 6.335507 |
| Held mixture | .117311 | .002262 | .090570 | 4.261278 |

The held mixture has y=x/2 in 80% of the trials and y=−x/2 in the rest. For |x|,|y| ≤ 1 allow .00001 per excess square and 10⁻⁷ per calibrated impulse. If using the nominal gains, the square error increases by at most 4·10⁻⁷(|uₙ|+|vₙ|)+4·10⁻¹⁴. Multiplying by the absolute weights gives less than .00736 nats per slope, with the modular reference fixed. The first two intervals are separated by more than .0456. These are conditional calibration tolerances.

The signed mean in every train channel is unchanged throughout those preparations. Superposition removes changes to the initial field from that particular difference, so greater sensitivity alone cannot make this reader see a source-induced delay. The separate [action measurement](../row_26/crossing_action.md) checks an energy transfer. Identifying either reading with stress in a surveyed volume, or assigning a gravitational field to the routing effect, still requires a physical implication.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_27
.venv/bin/python -B -m "$p.direct_marks"
.venv/bin/python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$p.test_direct_marks"
~~~
