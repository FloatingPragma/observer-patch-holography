# Which readings predict a reversal without knowing the preparation port?

**The two low line weights force an increase. They do not force a change of sign.** Adding four line populations and two ordinary charge histograms fixes the signs for every stationary mixture consistent with these readings. This calculation reuses the [mutual experiment](mutual.md) on the same six holders at Level 1, seed 2026120113, manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. The additional detector settings are predictions from the calibrated guide. No new pulse series was run.

[Certificate](port_control.py) · [Bounds](port_control.json) · [Checks](test_port_control.py)

## Eliminate the port assumption

Keep the stationary launch, the two circulation pairs and the matched three-count sweep of the original test. Allow any unknown populations x on its fifteen distinct modes. Number modes from zero by increasing phase θ on the calibrated branch [0,2π). Write wᵢⱼ = θⱼ−θᵢ, Cᵢⱼ = Re(Aᵢⱼ Bⱼᵢ) and

    Kₙ(w) = −sin w / (cos(2π/n)−cos w)
    rₙ,ᵢ = Σⱼ Cᵢⱼ Kₙ(wᵢⱼ),       Rₙ = rₙ · x.

The second equality for the reactive response follows by pairing opposite angles in the [pulse formula](mutual.md#predict-the-change-before-using-the-pulse-data). For pairs (5,6) and (1,2) fix just the two measured signed weights Wᵢⱼ = (xᵢ−xⱼ) Cᵢⱼ. Remove those terms from r₄₂₀−r₄₄₀. The remaining dot product lies between the smallest and largest remaining coefficients. Restoring the measured terms gives

    .5647 < R₄₂₀ − R₄₄₀ < .5942.

Errors of 10⁻⁷ per signed weight cost less than .0007 here at fixed kernels. The comparison concerns the change in the guide response across two frequencies, in the normalization before multiplying by β².

Even decreasing populations on this branch leave the sign undecided. Let uₙ be uniform on the first n modes. Put weight 2(x₁−x₂) on u₂ and 6(x₅−x₆) on u₆. Put all remaining probability on u₄ or u₈. The two nonincreasing mixtures have identical measured low weights. The responses at periods (440,420) are (−3.07428,−2.49854) and (−.34953,+.22987). On the chosen branch every nonuniform decreasing mixture gives a negative first reading, since each proper prefix does and the uniform mixture gives zero. This order is conditional on the phase cut. No thermodynamic energy order is inferred.

## A sufficient additional comparison

On fresh copies record the fifteen sharp lower-pair frequencies at release and again after one count. Append the separate populations of modes 1,2,5,6 using the same supplied line resolution as in the calibration. Call this vector Hx. Each histogram column is the distribution from one calibrated mode. For the predicted readings of the original +i preparation the following ranges hold without assuming how that preparation was made.

| Period | Lower bound | Upper bound |
|---:|---:|---:|
| 440 | −.50769 | −.31207 |
| 420 | +.07161 | +.26751 |

To verify each lower bound solve rₙ = Hᵀd + b e₁₂. Both b exceed 40, so d·Hx bounds the response below by positivity. Replacing index 12 by 11 gives b below −40 and an upper bound. The script checks maximum coefficient residual below 10⁻⁸ and ‖d‖₁ below 4000. Error of 10⁻⁶ per entry of Hx therefore costs at most .004 plus the residual at fixed calibration. Mixtures saturating each bound are checked numerically. These are conditional sensitivity calculations with the calibrated mode basis and kernels fixed. They do not cover drift of that basis or an arbitrary nonstationary launch.

The response is still that of a finite prepared medium. Neither a universal running coupling nor the identity of the lightest physical charged excitation follows.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.threshold_readout
.venv/bin/python -B -m "$p.port_control"
.venv/bin/python -B -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_port_control"
~~~
