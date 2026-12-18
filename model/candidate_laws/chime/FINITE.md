# 1 and 2a · What fits in a finite meter?

Two observers P and Q on one isolated edge keep each shared difference and both local momentum reports, in order. Given the same record they can compare predictions for their next reading. On the two tested records a meter with 64 levels per oscillator and 12 bits per report follows the Gaussian predictions for eight rounds. At 32 rounds one prediction for the mean of the next difference is off by 5.34 detector units.

This is a separate finite instrument on fresh preparations. It tests the [local comparison](FIELD.md) at unit corner weights and zero load impulse. The spherical runs use continuous meters. A round counts four recorded operations. No duration or sphere size is inferred.

## 1 · Preparation, detector and budget

[finite.py](finite.py) starts each independent oscillator in level zero, with variance 1/2 in both position x and momentum p. Truncate the lowering operator b at d levels. Take x = (b + b†)/√2 and p = (b − b†)/(i√2). One round reads x₁ − x₂, p₁, p₂ and x₁ − x₂. Use h = 1/3 and s = h/2ᴸ, halving **both** on each difference. L only selects a strength here.

For an observable A and a continuous pointer y the comparison operator is

```
K(y) = (s/π)^(1/4) exp(−s(A−y)²/2) exp(−ihA²/2).
```

For bin k the finite comparison applies the positive square root of the integral of K†K over that bin, then the same phase. Summing all bin effects gives the identity by Gaussian normalization. Integrating the effects before taking the square root defines a particular instrument. Forgetting the finer outcomes of a continuous write would give a different conditional operation.

There are 4,096 bins of width 1/64 from −32 to 32, with both extreme bins extended to infinity. The simulator samples the mixture of Gaussian pointers weighted by the spectral probabilities, saves only the integer bin and conditions on the whole bin. It retains coherence within the comparison. No overflow bin occurred. The 64-level pair needs a space of dimension 4,096. The shared transcript alone costs 48 bits per round before compression, or 1,536 bits at 32 rounds. Copies at both ends, other operations, timing and apparatus require separate accounting.

## 2a · Independent calculations on the same readings

One calculation uses the finite matrices directly. The other updates the Gaussian mean m and symmetrized covariance V from the recorded bin centres y. For A = aᵀz with z = (x₁,x₂,p₁,p₂), let c = Va, k = Ja for the canonical symplectic matrix J, and w = aᵀc + 1/(2s). Completing the square in the measured coordinate gives the mean shift and variance reduction. Multiplication on both sides of the density matrix adds s/2 of variance to the conjugate coordinate. The quadratic phase then gives the shear S.

```
S = I + h k aᵀ
m' = S (m + c (y − aᵀm)/w)
V' = S (V − ccᵀ/w + (s/2) kkᵀ) Sᵀ
```

The finite replay also evaluates the continuous operator at the bin centres to separate truncation from binning. The table reports the largest absolute error among entries of V at the end of each record. Each L uses one simulated record from d = 64, with prefixes of that record for shorter tests. Values describe those records only.

| L | Rounds | d = 8 | d = 32 | d = 64 | Continuous operator at d = 64 |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 0 | 1 | 1.54 × 10⁻⁵ | 1.20 × 10⁻⁶ | 1.20 × 10⁻⁶ | 7.77 × 10⁻¹⁶ |
| 0 | 8 | 0.644 | 0.000250 | 4.47 × 10⁻⁶ | 7.10 × 10⁻¹¹ |
| 0 | 32 | 5.53 | 5.37 | 5.28 | 5.28 |
| 3 | 1 | 2.27 × 10⁻⁷ | 2.32 × 10⁻⁸ | 2.32 × 10⁻⁸ | 1.22 × 10⁻¹⁵ |
| 3 | 8 | 0.787 | 0.000178 | 4.28 × 10⁻⁷ | 9.82 × 10⁻¹¹ |
| 3 | 32 | 12.4 | 8.93 | 1.26 | 1.26 |

**An observable consequence.** At L = 0 after 32 rounds the finite replay predicts mean 15.0104 for the next continuous difference pointer, against 9.6694 for the Gaussian filter. The latter predicts standard deviation 1.925. These are conditional predictions for a calibrated probe. At L = 3 the same mean differs by only 0.000406 even as a covariance entry differs by 1.26. A single difference can miss discrepancies elsewhere.

**Control for disturbance.** On one independent oscillator a single full x write changes the mean squared momentum from 1/2 to (1 + s + h²)/2 when its report is ignored. With s = h = 1/3 this gives 0.722222. Turning the phase off leaves 0.666667. Summing over all 4,096 finite branches at d = 64 gives 0.722220 and 0.666664. At d = 4 the corresponding results are 0.705467 and 0.662353.

## Limits of the comparison

The finite commutator is i times the identity minus i d times the projector onto the top level. The trace forbids the exact canonical relation in any finite dimension. The diagnostic saves the largest d times top-level probability at either end over the writes. At L = 0 and d = 64 it grows from 3.03 × 10⁻¹¹ by round eight to 16.66 by round 32. The experiment includes the free common coordinate and applies no active recentering of either oscillator. A changing cutoff, feedback or removal of the common mode requires a separate comparison.

[The three OPH premises](../../../docs/BASIS.md#the-three-premises) ask for more. A1 specifies a finite space for the complete port response. This test leaves its coupling to the memory and the full record budget open. A2 needs agreement through all changes of labels and overlaps. The pair uses one agreed orientation. A3 requires a relative entropy minimum for the compatible reference and constraints. The product preparation and Born sampling alone give no such result. Extending the field inference to finite meters requires error bounds across the entire preparation and measurement history as the screen is refined.

From the repository root with NumPy and SciPy installed, run the following to print the readings and comparisons.

```sh
python -c 'import json; from model.candidate_laws.chime.finite import audit; print(json.dumps(audit(), indent=2))'
```
