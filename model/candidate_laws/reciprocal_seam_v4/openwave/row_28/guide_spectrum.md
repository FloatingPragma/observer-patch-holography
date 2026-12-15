# Can the signed return readings resolve two different clock assignments?

**Yes, in a finite frequency comparison.** At frequency −1 the same guide readings give .57544 in linear time and .77015 and .76942 in two windows of logarithmic time with matched gain. The independently calculated continuum values are .57505 and .76918. The clock and gain are choices of the detector. This test does not establish which clock an observer carries.

[Two-guide preparation](guide_current.md) · [Source readings](guide_current.json) · [Frequency comparison](guide_spectrum.json) · [Calculation](guide_spectrum.py) · [Checks](test_guide_spectrum.py)

## 2a · What is measured and what is supplied?

Use the two equal-charge pilots on the supplied open guides. The four local taps on each guide record X and Y signs on fresh copies at each selected lag n, in complete A then B sweeps. The comparison uses the product Wₙ of the two reconstructed complex returns. It includes all attempts. Use W₋ₙ = Wₙ* as required by the same repeated unitary and the same launch and return mode. The calculation replays the full [tapes](guide_current.py) once and checks the saved sample. No fitted spacetime coordinates enter.

Use sample labels i=1,…,770, mᵢ=i/50 and a compact window h(t)=cos²(πt/4) for |t|<2 and zero elsewhere. Compare the real signed-frequency response

    R(s) = π Σᵢⱼ aᵢ aⱼ exp(is(tᵢ−tⱼ)) Wᵢ₋ⱼ.

This is a weighted comparison of lag records. No repeated probes occur during a single release. No frequencies, elapsed times or absolute gains of a physical detector are inferred.

* **Linear.** t=m−3, unit gain, quadrature step 1/50.
* **Logarithmic.** t=log(m/c), c=1 or 2, gain m at each end, quadrature step 1/i. This translates the same window by log 2 on the log clock.
* **Gain control.** Use the same log windows and hold the gain at one.

The weight a is 50 times the step, gain and window multiplied together. The first two choices both give a=h(t). The control gives h(t)/m. Only lags through 724 enter. The windows overlap and use the same data.

## Independent continuum prediction

Use the proposed linear kernel ∫₀^∞ w exp(−iwτ) dw with a positive-frequency convergence factor, equivalently −1/(τ−i0)². In log time multiplying by mm′ gives −1/[4 sinh²((t−t′−i0)/2)]. Its spectral weight in the same convention is

    S(w) = max(w,0) + |w|/(exp(2π|w|)−1).

Indeed, expand the second term in exponentials for |w|>0. Integrating both frequency signs adds the poles −1/(τ±2πij)² for j=1,2,… to the linear pole, giving the partial fractions of the stated kernel. For the linear clock retain just max(w,0).

With sinc(x)=sin(πx)/(πx), u=2v/π, use the exact transform H(v)=2 sinc(u)+sinc(u−1)+sinc(u+1). The continuum prediction is ∫ S(w) H(w−s)² dw. It uses neither the return data nor adjustable normalization. The same window and all settings are fixed when comparing the last frequency pair.

| s | Linear prediction | Linear reading | Log prediction | Log c=1 | Log c=2 |
|---:|---:|---:|---:|---:|---:|
| +.5 | 6.29201 | 6.29124 | 6.57338 | 6.57068 | 6.57269 |
| −.5 | 1.57962 | 1.57971 | 1.86099 | 1.86103 | 1.86099 |
| +1 | 9.99983 | 9.99804 | 10.19396 | 10.18859 | 10.19260 |
| −1 | .57505 | .57544 | .76918 | .77015 | .76942 |
| +1.5 | 14.29173 | 14.28811 | 14.39340 | 14.38380 | 14.39099 |
| −1.5 | .15456 | .15539 | .25623 | .25832 | .25675 |

All discrepancies are below .01. Even allowing .01 on each continuum response, the negative-to-positive ratio separates the two choices at all three frequencies. That ratio cancels a common gain on both signs. Omitting m gives **2.08624 and .52041** at −1. No common amplitude normalization rescues both translated windows. Reversing the sign of the clock differences interchanges the two frequency signs.

The signed difference alone cannot identify this thermal form. In both continuum comparisons R(s)−R(−s)=2πs∫h²=3πs. In the finite check the difference comes entirely from Im W₁=−1/2, giving 2π Σᵢ aᵢ₊₁aᵢ sin(s(tᵢ₊₁−tᵢ)). The extra even response discriminates the clocks. The finite window mixes frequencies. In particular, the log ratio at ±1 is about .0755, far from the unsmeared exp(−2π). These are finite tests of a proposed scaling, with no autonomous modular time, temperature or curvature determination.

## Resolution

For a sufficient absolute tolerance ε on each sign probability, the errors on the two return amplitudes are at most 4ε and 4√2 ε by their tap weights. Their magnitudes are at most one before measurement error. Thus each W error is at most 10ε+23ε² and each response error is at most π·259² times this since Σa<259 in every window. At ε=10⁻⁹ this is below .00211. This conservative sensitivity is separate from the measured finite-window discrepancies.

For the continuum integral fold negative frequencies onto w>0. Beyond w=128 and |s|≤1.5, |H(w±s)|≤5/|w±s|³ by the sinc formula, so the folded integrand is below 32/w⁵. On [0,128] use 12-point Gauss quadrature on each interval of width 1/8. On the complex circle of radius 1/4 about any midpoint, |H(z±s)|≤2 exp(1/2)<4. Also |z/(exp(2πz)−1)|≤exp(π/4)/4 by |sinh(πz)|≥2|z| in this strip, with the removable value at zero. The integrand there is bounded by 2100. The Taylor remainder past degree 23 on each real interval is bounded by 2100·4⁻²⁴/(1−1/4). Positive weights integrating through degree 23 give at most twice this error times 128. Including the tail gives less than 4·10⁻⁸ in exact arithmetic. The floating-point check repeats with 16 points and agrees within 10⁻¹⁰.
