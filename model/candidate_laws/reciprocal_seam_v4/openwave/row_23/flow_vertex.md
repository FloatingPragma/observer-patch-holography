# Five transfer scales from one sweep of charge motion

**Actual changes in charge and flux resolve five standing spatial profiles on one guide.** Two components of the return phase predict the other three and five separate two-charge transfer probabilities. After exchange is removed, the electric coefficient is **1/108 on all five**. A control that changes just the finest component escapes the first four phase comparisons and fails the fifth.

[Records](flow_vertex.json) · [Calculation](flow_vertex.py) · [Checks](test_flow_vertex.py) · [Temporal separation](cut_power.md) · [Independent recoil](folded_price.md)

## 2a · Measure the spatial difference operator

Use the [Level 4 guide](price_distance.md) on release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. These are calculated follow-ups. Use the compensated lower and colour 1 among ten vacancies, including the matching electric writes and parked exterior. Pairs sharing the first active contact A define six cells in this order.

    (2967,2964) (2996,2984) (3028,3031) (3030,2985) (2990,2991) (2989,2986)

Choose uniformly among the 132 sharp placements. Each holder counts two continuing records from release including waits, A then B. Compare each cell's net charge in thirds and each of the five intervening links' rightward flux against launch. Keep every outcome. Let Y and Z be these changes. The second moments give

    C = ⟨ZZᵀ⟩,       B = ⟨YZᵀ⟩ C⁻¹.

Here B denotes the difference operator, separate from the name of the second visit. The smallest eigenvalue of C exceeds .877. The columns of B are eⱼ−eⱼ₊₁, corroborating charge balance Y=BZ, also exact by the exterior writes. Motion spans all five columns. Stopping after A alone gives zero rank. The calibration uses comparisons of changes, with no frequency fit, probe pulse or identification of clock counts with seconds. On this tree the writes are constrained by charge. This test establishes excitation of the independent channels of a known continuity relation.

For unit eigenvectors u of BᵀB with eigenvalues λ>0 compare flux profiles u and unit charge profiles v=Bu/√λ. A measured change obeys v·Y=√λ u·Z. Call √λ the wave number in cell units, a discrete spatial derivative. On this path uⱼ=sin(k(j+1))/√3, vᵢ=cos(k(i+½))/√3, k=πr/6 for r=1,…,5, and √λ=2 sin(k/2). Indices start at zero. No periodic closure is used.

## Read a connected action without assigning an electric price to the detector

On fresh copies compare A alone with a coherent bypass including its phase reference. Record the bright rates of (I+z A)/2 for z=1,i, pooling the sharp launches uniformly within each pair of cells (i,j) of lower and colour. Twice the rates minus one give the real and negative imaginary parts of the normalized block trace Tᵢⱼ of A. Take Wᵢⱼ=−arg(Tᵢⱼ/T₀₀). The coherent comparison, phase stability, branch and matching of writes are supplied.

In distinct cells the two active rotations factor. In a shared cell there is a single rotation. For each, the trace after removing the mean price is twice cos √(g²+Δ²/4), with exchange coefficient g and electric detuning Δ. All factors are positive here since g≤π/4 and |Δ|≤16/108. The added control prices below are constant within each A block. Even allowing the full 11·16/108 electric range, g, and the larger control span 80/216 gives a difference below π. Thus W measures the block mean action relative to the reference. The following reduction uses these conditions on the local rotations. Unknown block-dependent phases would require calibration.

At sites x,y the flux at cut e is 3−3·1[x≤e]+1[y≤e]. On squaring and summing, the only nonadditive term up to one-site prices is 3|x−y|. The sharp block average distance is 2|i−j|+1[i=j]. The mean exchange price is (2−1[i=j])g. Hence, for the uniform electric coefficient χ,

    Wᵢⱼ = aᵢ + bⱼ + 6χ |i−j| + (3χ−g) 1[i=j],
    M = −Bᵀ W B = 12χ I + (g−3χ) BᵀB.

The second identity follows by differencing |i−j| twice. Any additive prices on the two cell labels cancel. The projected action uᵀMu is −λ vᵀWv. Use only components 1 and 4 of this projection to recover g and χ. All off-diagonals in this basis must vanish and the other three diagonal components must follow the same line. This holdout is by component of the phase table. The [earlier two-lower recoil](folded_price.md) independently predicts χ=w/36.

| Wave number | Projected action, rad | Transfer probability | Slower exchange, probability |
| ---: | ---: | ---: | ---: |
| .517638 | .314115 | .01149852 | .01277565 |
| 1 | .868731 | .00775837 | .00741996 |
| 1.414214 | 1.626352 | .00682631 | .00633633 |
| 1.732051 | 2.383972 | .00664214 | .00609689 |
| 1.931852 | 2.938589 | .00674582 | .00615971 |

## A separate two-charge detector

For each (i,j) supply an equal coherent sum rᵢⱼ of its two or four sharp words, each tagged by its own orthogonal reference label. The label is retained coherently through the terminal comparison. Launch Σrᵢⱼ/6, release for A, and test the normalized joint output Σvᵢvⱼrᵢⱼ. Count every failure. The reference selects the diagonal return of each word, so the probability is |vᵀT v/6|². This tests transfer between standing profiles in the joint analyser even though A preserves cell populations.

Predict M using the two components. Supply the measured magnitudes |T| and border phases Wᵢ₀,W₀ⱼ, which contain the one-body contributions. Recover each interior phase from

    Wᵢⱼ = Wᵢ₀ + W₀ⱼ − Σₐ<ᵢ,ᵦ<ⱼ Mₐᵦ.

Use |T| exp(−iW) for the forecast. The unknown common phase drops out. Both the original experiment and the control reducing every exchange by 20% and adding .04(sin i−cos 2j) radians per count pass within 10⁻¹⁰. The electric coefficient stays fixed. Uncalibrated common visibility would leave the phase comparison intact and rescale the absolute transfer forecasts.

**Selective failure.** In a separate changed-law control add (u₅·E)²/216 at each visit, with E the five cell-boundary fluxes. Within A this contributes a scalar. A forward lower-cell step changes the corresponding flux by 3 and a colour step by −1. Thus M gains u₅u₅ᵀ/36. The first four projected actions still pass. The last rises by 1/36 and its joint probability is .00684422 against .00674575 predicted. Interpreting the extra intercell price through a uniform all-link formula would give .0438153 at that mode. The planted price acts only on the intervening cuts.

**Resolution.** With component errors ≤.005 on each moment matrix and λmin(C)>.60, the difference-operator error is at most (.005√30+.05)/(.60−.025)<.14 in norm. Round only under the integer incidence premise. With calibrated bypass, let absolute probability errors be ε≤10⁻⁹. Every |T|>.49 gives phase error below 6ε per block and 12ε relative. Each entry in the projected M costs at most 4·6·12ε=288ε. Interpolation and extrapolation from modes 1 and 4 cost at most 1.54 times this, below 450ε. Prefix sums cost at most five times that norm bound. Including borders and visibility gives entry errors below 2300ε in predicted T up to phase. Since ‖v‖₁²≤6, a transfer probability including readout costs below 4700ε. These are sufficient tolerances on computed data.

## 2b · Scope

This calibration is independent of the price readings. It ranks spatial changes in matched charge and flux units on a finite path. It does not establish a canonical momentum of two asymptotic free particles. There is no proper length per cell, and a joint transfer to standing profiles does not fix the sign of a travelling momentum. The [survey conflict](folded_price.md#2b--does-the-measured-transfer-have-one-spatial-wave-vector) remains. The native result tests a constant early interaction. Delayed dressing, the lightest charged rest energy and an intrinsic onset of running remain open.
