# What action do three continuing counts determine?

**The registered visit generators determine a unique sweep action on the six-holder guide if all durations are scaled together continuously from zero.** The lowest joined price is .519542 radians per sweep, above .413299 for the independent triples. In that convention there is no joined line below this particular independent threshold. A coherent bridge measurement recovers the difference of means for every input. The observers still need a reason to identify this calibration with physical energy.

[Calculation](joined_action.py) · [All 90 prices and four experiments](joined_action.json) · [Endpoint checks](test_joined_action.py) · [First sweep](local_join.md) · [Interferometer](bridge_response.md)

## Can the cost of joining be measured?

Take the [two releases](local_join.md#what-the-holders-compare) between 1557806156 and 1557804864. The wiring comes from Level 202 radius 7,904, release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. These are simulated follow-ups on six seats. Use the same fixed exterior, write updates, parked faces and comparison of three continuing counts. Call the joined action J and the independent sum K. On fresh copies measure their stationary labels, with the reported yes probabilities equal to the respective means divided by eight. On other copies use the [coherent bridge comparison](bridge_response.md#why-a-single-output-port-works) to measure the difference separately.

| Launch | Isolated mean | Joined mean | Joined minus isolated | Bridge yes |
|---|---:|---:|---:|---:|
| Plus | 3.764598 | 3.948071 | .183473 | .50218420 |
| Minus | 3.686465 | 3.948071 | .261606 | .50311436 |
| Most negative change | 6.784779 | 2.144180 | −4.640600 | .44475477 |
| Most positive change | .631462 | 3.106652 | 2.475190 | .52946655 |

The last two controls are extremal rays of the difference V†JV − K on the 36 inputs. The bridge is between 1557806147 and 1557806144. Use the three coherent delays 1, 64 and 2,048 sweeps. The inferred difference is 84 times the deviation of the bridge yes probability from one half. A single sweep instead multiplies that error by 19,324 because a pair of lines differing by almost a turn gives nearly identical phases. Retaining a mark of the arm erases the contrast. With 10⁻⁵ total probability error and 10⁻¹⁰ angular error per line in the [forward selector construction](bridge_response.md#calibration-cost-and-resolution), the three-delay price error is below .0013 radians per sweep. These are instrument requirements. Coherent delays, the branch choices and the reference are supplied.

## Deriving the finite action

Use the [registered generators](../../dynamics.py) H₀,H₁,H₂ including the electric price on every visit. Define

    U(d) = exp(−id H₂) exp(−id H₁) exp(−id H₀).
    exp(−i J(d)) = U(d),   J(0) = 0,   J = J(1).
    L = i(ψ†ψ̇ − ψ̇†ψ)/2 − ψ†Jψ.

Variation gives iψ̇ = Jψ. One unit of this effective parameter reproduces the full sweep including every relative phase. Individual counts require the ordered visit generators. The interpolation d is a mathematical input to the calculation. The clock comparison involves only whole counts. This gives a finite action for these amplitudes. Deriving a general field action and a volume action from the same records remains open.

Sum the six interchanges of the four neutral ranks, counting equal labels as identity, to form N. Reversal R and N commute with every visit generator. The code checks this on each of the 90 words. Split by 3N + R. In each sector the sweep phases stay simple for 0 < d ≤ 1 under the numerical conditions below. Continuity from zero then forces every price difference within that sector to stay below a full turn. The determinant fixes the sum of prices to d times the trace of the sum of visit generators in the sector. At d = 1 raise the indicated number of the **lowest** phases in [0,2π) by 2π. Raising any other subset of that size would force a full turn between two prices.

| Sector | Dimension | Lines raised |
|---:|---:|---:|
| −1 | 12 | 1 |
| 1 | 18 | 3 |
| 5 | 24 | 1 |
| 7 | 21 | 2 |
| 17 | 6 | 0 |
| 19 | 9 | 0 |

The total range from .519542 to 7.134865 spans more than one turn. The full endpoint sweep is simple, so its analytic discriminant can have only isolated zeros on the path. Any other continuous Hermitian logarithm commutes with the constructed one at simple points, hence everywhere. Their difference has eigenvalues in 2π times the integers and starts at zero. Thus the continuation is unique even allowing crossings between sectors. The [resonant bridge](resonant_bridge.md) demonstrates why changing the path by independently turning on a link can obstruct continuity.

## Do the shorter delays select the same action?

On a stationary input, compare all [three successive delays](history_bridge.md#the-two-readings). The most likely harmonic selects the short prices for each isolated triple and their sum on all nineteen independent product lines. [On the joined guide](test_joined_delays.py) the three-delay prescription and the source continuation each add one turn on seven of ninety lines. They differ on **which seven**. In increasing bare phase order starting at zero, the continuation adds turns on lines 5 and 8 in place of 6 and 11. The winning probability exceeds the runner-up by more than .29971 throughout the joined spectrum.

For either initial mixture the delay prescription therefore gives 4.137483, versus 3.948071 from the source continuation. Measuring the actual visit costs after resolving the joined line and averaging gives 4.086860. The two generator conventions have the same minimum here. On [isolated six-holder determinants](fragment_flow.md) even the minima differ. The [bridge path comparison](bridge_path.md) tests whether one continuous assignment can also add on isolated copies.

## Sensitivity and controls

In each sector the sum of generator norms is below nine and the smallest gap of their sum exceeds .038. Up to d = .0001 compare with I − id ΣHⱼ. The remainder has norm at most 81d²/2 by differentiating the ordered product twice. The disks around the simple eigenvalues of this normal linear approximation stay disjoint, including when the remainder is added gradually.

For the rest of the interval compute the minimum chord g at each left endpoint. Move at most g/21. The unitary changes by at most 9g/21, less than half the gap. The code checks g > .000003 and residual below 10⁻¹² per normalized ray. Allow 10⁻⁹ total error in each endpoint eigenpair residual including the propagator. For a normal matrix each residual places a true eigenvalue within that distance. The disks stay disjoint with this allowance, certifying the line counts conditional on the numerical error. An independent endpoint reconstruction checks the sector traces and full propagator.

A [one-turn calibration](bridge_response.md) gives 3.437206 for **both** joined means. The inferred changes are negative on both initial mixtures. They are positive on both under continuation from zero. Every free whole-sweep record is unchanged. Reprogramming the price detector makes the two alternatives measurable as different questions. This is why neither the coherent bridge test nor the isolated threshold alone establishes rest energy. The [signed ten](fragment_flow.md) requires its own four-count calculation.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_15
.venv/bin/python -B -W error -m "$p.joined_action" --mounted
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_joined_action" "$p.test_joined_delays"
~~~

Omit `--mounted` to use the deposited wiring.
