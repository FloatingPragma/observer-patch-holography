# Timing matters for the sign of the inferred source

**A common smooth radial map can preserve all three energy and pressure moments, pass the blank comparison on every complete sweep, and still predict a negative local increment for ψ.** The two single-visit controls in [the sign test](shell_signs.md) distinguish it. Their timing is part of the proposed calibration.

[Integer checks](test_mixed_shell.py) · [Observer readings](shell_signs.json) · [Mixing components within one visit](snapshot_split.md)

## 2a · What one sweep can miss

Keep the [Level 4 guide](stress_balance.md) 291–290–481–483–480, numbered 0 to 4. Use equal-charge colours and the same fixed exterior. Each observer counts visits A then B, including waits. Use fresh copies for each readout with no earlier interrogation. Write E and S for the five energy and pressure readings, averaged over both visits. Compare to all equal colours, which give zero. For any vector V put

    C = V₂,   N = V₁ + V₃,   D = V₀ + V₄,   W = D − C/36.

For V = E or E+S, **W is nonnegative on every uninterrupted sweep**. The [exact check](test_mixed_shell.py) below proves this for arbitrary mixtures and coherences. Yet the [stationary difference](stationary_pair.md) ψ minus reference gives E = (0,1,2,1,0)/3 and S = 0. Thus W = −1/54 on both differences. Directly on the single A reading of 11222, E = (0,1,1,0,0) and W = −1/36. Such a snapshot cannot be the energy averaged over a full sweep on any physical input.

There is a related short warning about mixing components. At A let Pⱼ denote the odd projector on link j, with links numbered from one. The waiting end gives E₄=P₄+T₃†P₄T₃. The operator 4E₄−P₃ squares to seven times itself. Hence E₀+E₄−(E₂−S₂)/8 is nonnegative at A on every input. Reflection gives the same result at B. The ψ difference gives −1/12 at either visit. That scalar alone need not reproduce any moments. See the [single-visit construction](snapshot_split.md) for that question.

## 2b · A counterexample retaining the moments

Use the [shell convention](../row_27/equal_shells.md) with x in units of the first radius. Map E to m′ and S to x²p by the **same** linear procedure. The requested moment at i=1,2,3 is half the integral of (i²−x²)₊ against the corresponding profile. An atomic rule with masses 12(C,N,D) at 0,1,2 gives the measured moments.

Instead take four smooth unit-integral bumps in y=x², symmetric about .01, 1.01, 4.01, 2.5 respectively, each supported within .004 of its centre. Use 2x times each bump as the density in x. Thus no bump straddles a measured radius. Let the masses be 12(a,b,c,W). Determine the first three coefficients from

    [ 99    0    0    0 ] [a]   [100    0    0] [C]
    [399  299    0  150 ] [b] = [400  300    0] [N]
    [899  799  499  650 ] [c]   [900  800  500] [D]
                          [W]

Each entry is 100 times the mean of the corresponding positive-part kernel. The triangular system preserves all three moments for every input. For ψ minus reference the four energy masses are approximately **8.080808, 8.057160, .084423, −.222222**. The moments are exactly 4,28,68. Pressure vanishes for this difference. Within the annulus from 1 to 2 the inferred enclosed mass therefore decreases by 2/9 across the fourth bump, despite equal shell averages.

**Why every comparison to blank passes.** At the intermediate stop, pull the A readings forward and the B readings back to that stop by the native turns. The [test](test_mixed_shell.py) forms all four coefficients for both E and E+S as Hermitian operators. It separates the five possible colour multiplicities up to renaming. Swaps preserve each block. In each block the uniform vector is dark and every row sums to zero. Subtracting a multiple of that vector makes the first coordinate zero without changing the quadratic form. On the remaining coordinates, clear denominators and split real and imaginary parts. All leading minors are strictly positive by fraction-free integer elimination. The initial dyadic operations use at most 30 columns per block. The test checks exact scaling to Gaussian integers before applying the rational map.

This gives smooth nonnegative m′ and m′+x²p against blank on complete sweeps, including stationary ones. For moving trials this latter comparison omits flux. It does not certify the two directed null contractions with nonzero flux. The counterexample concerns the sufficiency of moment and sign data. No metric, radial survey or source dynamics producing these profiles was established. Applying the same component calibration to the separately timed positive controls would exclude this map.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_mixed_shell"
~~~
