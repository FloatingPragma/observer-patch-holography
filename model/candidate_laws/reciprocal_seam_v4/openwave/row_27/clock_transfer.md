# Three pulses on two clocks

**Three one-way signals can reject a stationary transfer even when the clocks have unknown offsets and rates.** Conversely, finitely many stations with calibrated clocks and perfect light timings still leave the volume between them undetermined.

[Conditional numbers](clock_transfer.json) · [Calculation](clock_transfer.py) · [Checks](test_clock_transfer.py) · [Four timestamps on one clock](conformal_echo.md)

## What the observers would compare

In Level 202 group 4077605815 the [two triples](../row_26/response_ranges.md) and [collision detector](../row_26/neutral_collision.md) compare preparations. Suppose the separation of `centre` and `twinA` identifies an optical distance d = acosh(1.25) = ln 2 between a central observer A and a station B at fixed optical radius. This identification and the two proper clocks are extra premises. **There are no measured signal times in this receipt.**

A records three ordered sends and B records their identified arrivals by the same radial route. With consecutive gaps ΔAᵢ, ΔBᵢ compare

    Q = (ΔB₁ / ΔA₁) / (ΔB₂ / ΔA₂).

Independent positive affine clock changes cancel. Two pairs of timestamps always fit an affine relation. The third pair tests it. Any static geometry with stationary stations, fixed path and fixed delays gives Q = 1. Clock drift, path changes, variable delays and moving stations need independent controls. No reflector is needed.

Use the [same optical coordinates and two candidate metrics](conformal_echo.md). In the flat diamond a centre send at η has proper time a = tanh(η/2) in units of L. B receives at η + d. Its proper reading b in the same units obeys

    db/da = (1 + cosh η) / (cosh d + cosh(η+d))
          = 1 / (cosh d + a sinh d),
    b = log(1 + a tanh d) / sinh d + constant.

The slope decreases strictly for d > 0, giving Q > 1 for every ordered triple. B moves in flat inertial coordinates. A changing transfer tests these clock and trajectory assumptions without identifying curvature.

## A finite margin

Supply the true send readings a = (−.8, 0, .8) independently. At ln 2, the two receiving gaps are .871902L and .522723L, giving Q = 1.668001. For z = .8 tanh d, Q = −log(1−z)/log(1+z) increases with z. After dividing both logs by z, the numerator integrates 1/(1−zu) and the denominator integrates 1/(1+zu) over u from zero to one.

Allow |δd| ≤ .02 and 5% relative error in each of the four true gaps, including all residual delays and clock errors. The ratio can change by a factor (21/19)² either way. The stationary upper bound is below 1.23 and the flat lower bound exceeds 1.34. For an exact check, exp(−.04) > .96 gives z > .8 × 71/121. At that rational endpoint the first fifteen log terms bound the numerator below and the denominator above. The [tests](test_clock_transfer.py) also integrate the receiver clock independently. At 10% the error windows overlap. Arbitrarily short sends near the diamond tip have no uniform margin.

## What even calibrated clocks leave open

In the static optical metric ds² = N²(−dη² + dχ² + sinh²χ dω²), choose any finite set of station radii χⱼ including 0 and d. Compare the de Sitter reference ε = 0 with ε > 0 using

    b(χ) = exp(−χ²) ∏ⱼ (χ²−χⱼ²)²,
    N(χ) = R exp(ε b(χ)) / cosh χ.

At every station N and its first derivative agree exactly. Station clock histories, relative rates, stationary accelerations and null paths, timings and bearings agree. Higher powers can preserve any finite number of local derivatives. Yet the proper volume 4π∫₀ᵈ N³ sinh²χ dχ strictly increases since the integrand increases between stations.

With only 0 and ln 2 both profiles give rate .8, distinguishing a constant lapse if clock units are calibrated. The volumes in R³ units for ε = 0 and 1 are about 1.027308 and 1.031877 by midpoint sums. The strict difference follows analytically. A finite clock and light survey alone cannot select a unique stationary radial profile. An independent interior measurement or a theorem constraining the admissible profiles is needed to infer volume and connect a source to OW-27.

Run from the repository root using the saved `conformal_echo.json`. Only the tests need SciPy and pytest.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_27
.venv/bin/python -B -m "$m.clock_transfer"
.venv/bin/python -B -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_clock_transfer"
~~~
