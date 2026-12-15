# Can a local field comparison check the two clock readings?

**The change of each duration is accessible without knowing the gain at either station, provided each gain stays fixed.** This requires an independently identified canonical test field that follows the geometry being surveyed. Reusing the unperturbed field with its original delays and gains supplies no gravitational response.

[Checks](test_interval_gain.py) · [Two arrivals and shell markers](shell_events.md) · [Release comparison](release_count.md) · [Fixed-field control](ball_metric.md)

## 2a · An instrument that uses no prediction of the lapse

Inner at u=1/4 emits two identified fronts. Outer at v=1/2 receives both. Match trials on blank and driven preparations. At each station separately, centre two smooth windows on its two local events. Give both the same template with half-width **5% of the observed spacing on that station's own raw clock**. The reader needs locally affine clocks across these windows, but neither their proper time per tick nor synchronized origins. Use prearranged gates or repeated matched schedules, resolve the window shapes, and normalize each integral to unit weight on the raw clock.

Call the two integrated readings X and Y. Obtain C, minus the real symmetrized covariance, from [Var(X−Y)−Var(X+Y)]/4. This requires phase-preserving sums on separate copies with controlled noise. Measuring X first could disturb Y. An unknown local gain g multiplies both linear readings. Retain every trial or calibrate selection. The calibrated shape in the [test](test_interval_gain.py) is proportional to exp[1−1/(1−400y²)] for |y|<.05 in units of the spacing.

For a true proper separation d, assume the [canonical short-distance coefficient](../row_28/current_field.md) on the **same physical clock path** in each experiment. For proper lag s the real connected covariance has leading term −1/(4π²s²), with relative remainder tending uniformly to zero over the sampled lags. Smearing gives

    C = g² K (1+e)/d²,
    K = ∫∫ w(y)w(z) / [4π²(1+z−y)²] dy dz.

Here e includes the residual and measurement errors. Sharpen the spacing while retaining the normalized template. Take the blank and driven versions of each frame pair and compute

    Lᵣ = −½ log(Cᵣ,driven/Cᵣ,blank),
    Δ log(dᵥ/dᵤ) = Lᵥ − Lᵤ    in the short-spacing limit.

Each Lᵣ separately gives Δ log dᵣ at that resolution limit. The formula uses no mass, position, predicted frequency shift or absolute gain. With |e|≤ε<1 each L costs at most atanh ε and the difference costs twice that. To infer a first variation, take the short-spacing limit at each drive before differentiating, or bound the derivative of the residual. Uniformly small errors on values alone need not be small after division by a tiny drive.

## 2b · What the independent test should return

On the supplied unit de Sitter blank write qᵣ=√(1−r²). On a fixed ray, the [flat comparison](ball_metric.md) has m=exp(T)/(2qᵣ), spatial position m r n and field gain m. Direct substitution gives the unamplified covariance

    −1/[16π²qᵣ² sinh²(ΔT/2)].

For stationary propagation the two stations see the same static-time spacing ΔT. **With a common gain only**, √(Cᵤ/Cᵥ)=√.8 exactly, even before shortening the spacing. This checks the clock ratio against a reference known independently of the filter. Setting each gain proportional to qᵣ would instead erase it. The two-preparation comparison above allows unequal gains.

Use the [shell schedule](shell_events.md), with reference proper emission spacing .005. All windows fit. For any sampled lag let x be half the corresponding static-time separation. Then x≤1.1·.005/(2qᵤ). The exact kernel divided by its leading term is (x/sinh x)², losing at most x²/3 by the series bound sinh(x)/x≤1/(1−x²/6). The blank loss is below .00000270 and its bound quarters on halving the spacing. This bound concerns only the blank.

In a separate **synthetic** control change qᵣ to √(qᵣ²−.002/r) and change the common static-time spacing by 3%. The leading reader retains a positive log-ratio change above .0016 even with gains .9 and 1.2. A smooth added covariance biases the finite result and falls away quadratically here. Let each gain instead change by the same factor as its proper duration. All four leading readings then mimic unchanged clocks exactly.

The [prepared guide signs](../row_28/guide_current.md) support a scalar construction with supplied delays and normalization. They do not establish a stable independent probe of a perturbed metric or a continuously refinable local clock. A smooth change of the field preparation alone preserves the singular coefficient. Even a successful clock comparison leaves proper spatial coverage, marker density, area balance and unfitted strength separate.
