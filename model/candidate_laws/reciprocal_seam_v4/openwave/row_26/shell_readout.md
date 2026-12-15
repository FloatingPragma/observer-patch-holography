# One empty shell can test the inverse-square prediction

**We can use a moving spherical pulse to test a stationary exterior.** The pulse has a rest frame and a known energy ratio across two preparations. It need not be a stable particle. One measurement on the volume between two spheres would fix the exterior strength under the conditions below. An alternative is to establish entropy equilibrium on the two enclosing regions. The absolute strength must still follow from an independent calibration.

[Predictions](shell_readout.json) · [Calculation](shell_readout.py) · [Checks](test_shell_readout.py) · [Finite identities](ShellReadout.lean) · [Two-sided pulse](pulse_curve.md) · [Light and clock window](../row_27/pulse_window.md)

## What the observers compare

Use the [two compact scalar pulses](compact_current.md) with widths b=1/80 and 1/160. Keep their central event, reference, subtraction and aperture convention fixed. C reads a temporal field mode on its own clock. D estimates the energy from velocity correlations on repeated preparations. Independent surveyors determine proper volume between two **fixed areal radii** by circumferences and radial distances on the common rest slice. On prearranged matched trials Inner and Outer compare freely released probes and the direction and spacing of the same two signals. Ranges and the clock conversion must come from the same geometry.

The unit de Sitter radius, gain A=m, c=ℏ=1 and the physical correspondence of field, clock and region are hypotheses. The contact signs are simulated on prepared 24-holder guides with two continuing writes per sweep. The pulse and field apparatus are supplied. This is separate from the fixed-field Level 202 gain example in the [directed beam test](beam_response.md). No cross-calibration is inferred.

## 1. Only the difference of two balances is needed

Write qᵣ=√(1−r²), xᵣ=1/qᵣ. The [same effective preparation](pulse_curve.md) gives regional entropy slope Yᵣ at r=1/4, 3/8 and 1/2. In these units the independently weighed static energy is E=M/2. For all three regions

    r Yᵣ/(2qᵣ) = π(E xᵣ − N₀).

The unknown interior moment N₀ is common. The total E is also insensitive to [the extra scalar curvature coupling](coupling_choice.md) when the pulse is zero on a collar of the rim. Do not use this insensitivity to choose an action.

Let Vᵣ′ be the change in proper three-volume at fixed areal radius. Moving the rim back to the reference volume changes its area by −2qᵣ Vᵣ′/r because dArea/dVolume=2qᵣ/r there. This first-order conversion needs an admitted change of the region and a common rest slice. The reference slice has zero extrinsic curvature. Include any change of the matter reading caused by this adjustment. With the rim and subtraction controls define the weighted residual

    Rᵣ = r Yᵣ/(2qᵣ) − η Vᵣ′.

Independent fixed-volume stationarity gives Rᵣ=0. For u<v subtract the two residuals. The entire common interior term cancels.

    η δV_shell = π E (xᵥ−xᵤ) + Rᵤ−Rᵥ.

**Equal residuals suffice for this one prediction.** This is weaker than proving stationarity separately. Establish the difference independently, without prescribing a volume from the energy. The expression uses the difference of two weighted regional entropies. It is not the entropy of the shell. A shell survey uses no volume inside u.

## 2. Why the exterior can be stationary while the source moves

Assume spherical symmetry, a smooth untrapped annulus throughout the [confirmed support window](../row_27/pulse_window.md), and the vacuum equations there to first order. On the two-sided path the field has zero exterior stress change there in the distributional first variation. Exact support at nonzero drive is not assumed. Transferring this fact to zero geometric response δ(G+3g) requires a theorem. The [pointwise stress hypothesis](beam_response.md) would suffice in vacuum even without knowing any coefficient. Alternatively establish the exterior contractions by the [regional route](../row_27/exterior.md). Empty support alone does not do this.

Use areal coordinates in the annulus, with F>0 and

    ds² = −exp(2φ) F dt² + dr²/F + r² dΩ²,       F = 1−r²−2m(t,r)/r.

The time label t is local to this chart. Writing the upper index first, the mixed components of G+3g are

    (t,t) = −2 ∂ᵣm/r²,     (r,t) = 2 ∂ₜm/r²,     (r,r)−(t,t) = 2 F ∂ᵣφ/r.

The [symbolic test](test_shell_readout.py) obtains them using the two-dimensional radial connection. Thus the first variation μ of m is constant on the connected window and the lapse correction depends only on t, absorbed by relabelling t. This is the local spherical vacuum argument with a cosmological constant ([Schleich and Witt](https://arxiv.org/abs/0908.4110)). A stationary interior or an eternal exterior is unnecessary.

Integrating the radial volume element on the shell now gives

    δV_shell = 4π μ ∫ᵤᵛ r dr/qᵣ³ = 4π μ (xᵥ−xᵤ).

Hence μ=E/(4η) if the paired balance holds. An error ≤ε in the residual difference costs at most ε/[4πη(xᵥ−xᵤ)] in μ, before survey, source and vacuum-equation errors. The free-release geodesic gives d²r/dτ²=−∂ᵣF/2. Subtract the vacuum expansion r to predict **−μ/r²** per unit drive. Identifying G=1/(4η) needs the same independent normalization for the source and ruler. A lapse proportional to √F times a radius-dependent factor can preserve shell volume while changing both probe and light readings. The vacuum lapse equation or its equivalent is essential.

## 3. A frequent binary answer for a blind survey

The [individual mode clicks](pulse_click.md) can be extremely rare on blank trials. Use a different instrument. Let h_b(T) be the measured odd pulse profile at C, T=m−1/2. Collect the single real quadrature X=∫ f(T) ψ(T,0) dT with

    f = √b₁ h_b₁ + √b₂ h_b₂.

C keeps the same filter on both preparations. The two summands have the same squared norm because h_b(T)=h₁(T/b)/b. The inner products ⟨f,h_b⟩ are consequently proportional to 1/√b. This filter **uses both templates**. The energy ratio is checked separately by D. The filter is not an independent discovery of that ratio.

In the ideal Gaussian field the blank variance in this normalization is

    σ² = ∫₀^∞ ω |f̂(ω)|² dω/(4π²)
       = ∫∫ [(f(T)−f(S))/(T−S)]² dT dS/(8π²) = 9.02419349.

The last integral includes the part with one point outside the support. The two calculations agree numerically. C reports just whether |X| exceeds σ. On blanks the probability is .31731051. For a fair shift ±√t ⟨f,h_b⟩ at fixed variance, differentiating both Gaussian tails gives the probability slope p′=exp(−1/2)⟨f,h_b⟩²/(√(2π)σ²). The [two-sided path](pulse_curve.md) has the same derivative for this bounded answer. Its finite-t rates need not equal a shifted Gaussian mixture.

| Pulse | E from stress | p′ | Required η δV from 1/4 to 1/2 | Required η times inward correction at 1/4 and 1/2 |
| --- | ---: | ---: | ---: | ---: |
| Wide | 14.202166 | .06532839 | 5.439086 | 56.808665 and 14.202166 |
| Narrow | 28.404333 | .13065678 | 10.878172 | 113.617330 and 28.404333 |

At 256 sweep intervals per wide half-width, the guide signs give normalized shifts within .0001 of .519601 and .734826. A frozen turn gives zero. This checks the linear drive. The blank noise and binary rates are predictions on the supplied field.

**One survey on blanks.** For independently recorded volume let D be the mean volume above threshold minus that below it on blanks. Retain every trial. The exact derivative of its mean is D p′ + B with B the blank-probability-weighted changes within the two groups. Require compatible records, common geometry and a separate bound on B for each drive. When B=0, the target for ηD is **83.25761** in horizon units for either width. The two sub-shells split that number into **31.36493** and **51.89268**. These are volume differences times η, with units of length in entropy units. They are distinct from the area differences in the beam test. If |B|≤e its contribution to the required gap is bounded by ηe/p′.

**What would rule this out?** A survey restricted to the local scalar observations in the empty shell on the fixed background has zero derivative. The original coherent shift vanishes there, and the bounded readings on the two-sided path have that same first derivative. Then B=−D p′ even if the blank answers are correlated. A genuine volume test needs independent geometric comparisons. Guard against correlated detector noise by checking the same geometry on separate instruments.

For blank probability p the law of total variance requires SD(ηV)≥√[p(1−p)] η|D|. The full-shell target needs at least 38.75 in horizon units. For an absolutely normalized nonnegative survey with D>0, ηV₀≥pηD. The reference volume 2π[asin r−r qᵣ] from 1/4 to 1/2 is .502449. This gives η≥52.57 in the chosen units if B=0. A signed or offset estimator has no such bound on its mean.

**Controls.** Shuffle the central bit between trials after the independent survey. A deterministic blank volume or shuffling gives zero gap in expectation. Use only the wide shape as filter and the required narrow-to-wide gap ratio becomes 3.37749. One fixed blank gap cannot satisfy both of those equations with B=0. The conditional-response premise must therefore be justified for the specific instrument. The more populated groups solve a sampling problem only. One could instead establish the two stationarity premises directly without any conditional survey.

**Status.** This reduces the source and timing requirements for a finite exterior comparison. Independent stationarity or its shell consequence, the geometric vacuum constraints, physical normalization and the shared clock and light interpretation remain open. The result supplies no particle rest mass. Run `python -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.shell_readout` and the [tests](test_shell_readout.py) from the repository root.
