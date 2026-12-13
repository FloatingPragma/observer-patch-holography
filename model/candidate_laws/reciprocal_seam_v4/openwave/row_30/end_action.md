# What do the ends contribute to the wave action?

**The ten observers can distinguish a stationary charge pattern with a frequency inside the gap of the moving waves.** Reversing the field gradient exchanges the two end readings. The finite action predicts exactly one such mode for every length of this repeated guide. Its frequency relative to the carrier cannot serve as the rest frequency of the interior wave.

[Port probabilities](end_action.json) · [Calculation](end_action.py) · [Interval proof and comparisons](test_end_action.py) · [Interior experiment](README.md#the-comparison) · [Persistence](../row_04/charged_wave.md)

## What the holders can check

Use the same path (1207,1204), (1192,1236), (1239,1238), (1244,1247), (1245,1237) on Level 4. Release 20261203-electric-seams-v1, seed 2026120113, manifest SHA-256 c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6 supplies the priorities. The measurements are simulated follow-ups. Keep the one lower among nine vacancies, all nine enrolled links, three held colours, parked faces and fixed exterior per setting. Each sweep takes two continuing counts on each holder's own clock, waits included. Include every electric write when comparing placements.

Prepare a copy of the lowest mode of the finite difference equation below. Use the calibrated local contacts and end waits to select it. Take each sharp position or interference reading on a fresh copy. At each stop sum the two charge probabilities in each cell. These are probabilities of finding the lower, in path order.

| Field f | Interior half-gap | Finite mode angle | First cell | Last cell |
| --- | ---: | ---: | ---: | ---: |
| −1 | .025009 | .000486 | .172757 | .229237 |
| 0 | .075021 | .004358 | .125265 | .292187 |
| −2 | .025009 | .000486 | .229237 | .172757 |
| −3 | .075021 | .004358 | .292187 | .125265 |

Angles are positive magnitudes in radians per sweep relative to the centre of the interior bands. A common phase per count drops out of the calibration. Reversal f ↦ −3−f reflects the chain. The zero-field upper control has a uniform .2 and zero gap. The charged sharp probabilities persist at **every count**. A sweep preserves the ray. Each cut is crossed during only one visit per sweep, so its total probability transfer on that visit must vanish. A record distinguishing the initial position leaves every launch charge probability unchanged but shifts at least one charged position probability by over .0036 after two counts. An absolute error below .001 per probability resolves this difference.

The interior launch and the stationary pattern are different preparations. At zero pitch the original Z launch has squared overlap .483017 and .443050 with this mode for −1 and 0. A projection on the calibrated mode tests that prediction. The two central stops used for the [dispersion test](README.md) keep their original interpretation. Following the entire finite pattern for longer requires both ends.

## Derive the boundary terms from the waits

Remove the common phase per visit from the mean electric cost plus g = π/4. Reverse the sign in alternate cells as in the [interior derivation](../row_02/three_cells.md#a-local-action). In these units let T be the two visits together. Set

    d = (6f+9)/216,   w = √(g²+d²),    b = cos w + i d sin(w)/w,
    t = i g sin(w)/w,    p = |t|²,     μ² = 4(Im b)².

The first visit A has diagonal b,b* and off-diagonal t in each cell. The second visit B between cells has diagonal b*,b in path order and off-diagonal −t. Its unpaired left and right positions get exp(i(g+d)) and exp(i(g−d)) because they wait and pay only electric price. Put l = exp(i(g+d))−b and r = exp(i(g−d))−b*. With T = BA,

    K = 2I − T − T† = (I−T)†(I−T),
    x†Kx = μ² ‖x‖² + p Σⱼ ‖xⱼ₊₁−xⱼ‖² + x₁†Lx₁ + xₘ†Rxₘ,
    L = [[p−2 Re(l b), −l t], [−(l t)*, p]],
    R = [[p, −(r t)*], [−r t, p−2 Re(r b*)]].

Here xⱼ contains both amplitudes in cell j of m. In the product BA plus its adjoint the interior terms mixing the two components cancel. Each neighbouring cell contributes p times the identity in that sum. Replacing a boundary diagonal by its wait adds one row to BA and its conjugate column to the adjoint. This gives the two displayed forms including p on the diagonal to compensate the missing neighbour. The calculation applies to any repeated guide of this form with the specified end waits. The registered ten-holder path has m = 5.

The source gives a discrete action up to normalization,

    S = ½ Σₙ (‖xₙ₊₁−xₙ‖² − xₙ† K xₙ).

Vary real and imaginary parts at each internal time. The equation xₙ₊₁ + xₙ₋₁ = (2I−K)xₙ follows. Impose x₁ = T x₀ for the initial time pair to select the registered solutions. The first-order visits are essential. The second-order equation alone admits additional solutions.

**Read K without an absolute phase.** For a normalized launch use eight ports comparing matching positions across neighbouring cells. Each returns |a−b|²/2 in the demodulated basis. Multiply their sum by 2p. At each end use both sharp probabilities and the two ports |a−ub|²/2 for u = 1,i within that cell. With h the average sharp probability, the real and imaginary parts of a* b are h minus the first port and the second port minus h. This determines the last two forms. Add μ². On the stationary launch the result is 4 sin²(angle/2). The marked launch gives above .99. At exact contact and preparation calibration, error ε per port or position costs at most 17ε in K. The eight ports cost at most 8ε, the four diagonal coefficients at most 2.4ε, and the two complex off-diagonal terms at most 8√2·.51ε. At ε = 10⁻⁶ this separates the charged values from the predicted interior floors. The displayed angles use ideal probabilities.

## Why just one mode lies below the interior

Take d positive. The [interval test](test_end_action.py) checks both d = 1/72 and 1/24. L is positive definite and R has just one negative eigenvalue −χ. Removing that single negative direction leaves K ≥ μ²I as a quadratic form. For existence take α = p/(p+χ), h = μ²−χ(1−α) and complete squares,

    x†(K−hI)x = (p/α) Σⱼ ‖xⱼ−αxⱼ₊₁‖²
               + x₁†(L−χαI)x₁ + xₘ†(R+χI)xₘ.

On a normalized negative eigenvector v of R, v†Lv < χα. The check uses the projector (λ_max(R) I−R)/(λ_max(R)+χ). Set xⱼ = α^(m−j) v. The sum and right term vanish, giving a Rayleigh quotient below h. Conversely every quotient is at least h + min(0, λ_min(L)−χα). These bounds put the unique angle in (.00046,.00050) or (.0041,.0044) respectively at every length. Since K commutes with T, its simple lowest eigenspace is a stationary ray. Removing the end terms from the action would exclude the observed value. Neither the uniform interior nor the carrier alone accounts for it.

## Does the wave energy move with the lower?

There is a local positive reading with an exact balance. For consecutive sweep amplitudes x,y the difference equation preserves

    E = ½ (‖y−x‖² + Re(y†Kx)).

Subtract the expression at successive sweeps and use the difference equation. On compatible launches y = Tx it reduces to x†(K−K²/4)x = ‖Hx‖², H = (T−T†)/(2i). A mode with angle θ reads sin²θ. In each cell sum the squared moduli of the two rows of H applied to x. Each row involves at most three neighbouring cells. A normalized projection onto its conjugate column, multiplied by its squared norm, measures the contribution. The phase settings, coherent routing and carrier are supplied. There is no need to read past and future copies of one trial.

Since HT = TH, Hx propagates by the same two visits. A conserves the sum in each cell. B transfers it across the cut by the change at the right port of that cut, leaving no extra end term. On the sharp launch at 1236 the lower crosses to the right of 1236–1239 with probability above .2499 after two counts. **The integrated wave energy on that side falls by over .265**, in the stated normalization. The drop agrees with the change at the single port 1239 on the filtered comparison. Measure the normalized rows of AH at launch and H after the sweep, multiplying the respective yes probabilities by their squared row norms. Here A acts in the first visit. The carrier commutes with it and a common phase drops out. These opposite transfers concern an arrival probability and one local decomposition of a quadratic energy. They exclude pricing that density by a fixed positive multiple of the local lower probability.

This conserved field reading depends on the difference equation, clock and normalization. Matching it to the [response to duration](../consensus/lapse.md), the work of a physical source or the stress in a reconstructed volume requires further comparisons. No physical rest mass, localization independent of the ends or additional row credit follows.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_30
.venv/bin/python -B -m "$p.end_action" --mounted
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_end_action"
~~~
