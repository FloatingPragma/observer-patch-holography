# One clock weight, two possible gravitational responses

**The same recorded signs give the enclosed energy divided by the reference radius.** The weight of a sign pair must follow the sampled clock label. Without it, translating the pulse leaves the reading unchanged although its static energy changes. This is a measured source comparison in calibrated units. To infer gravity we still need independent records of how the source changes clocks and rulers.

A conditional shortcut follows. If the two physical responses depend only on this one quantity with homogeneous gains, **one observer's three reply frequencies** separate the two gains. Alternatively, two local entropy bounds at one point make them equal. The latter route needs just one independent strength test after that.

[Sign trials and response controls](sky_clock.json) · [Calculation](sky_clock.py) · [Tests](test_sky_clock.py) · [Finite identities in Lean](SkyClock.lean) · [Earlier scalar construction](cft_source.md) · [Echo instrument](three_deadlines.md)

## 2a · Comparison from the actual sign protocol

Use the [prepared E,D guide pairs](six_marks.md). Count two continuing writes per sweep on the taps. Use the supplied dilation chart, with N sweeps per comparison unit. The registered exchange is unchanged. These are simulated trials on prepared paths. In the supplied conformal coordinates write m for the observation label, X for the spatial displacement from the source worldline, and w=|X|/m. C draws a uniform direction ν in the reference frame of the reconstruction. At the nearest sampled label to s=m−ν·X both sign pairs use **that same stop**, with independent tap choices. The calibrated clock label is sᵢ=1/8+i/N. This uses C's stored history over an interval. The comparison is available after the reports have been assembled.

For blank probability c of one pair and sign-agreement probability pᵢ on two pairs with the same hidden sign, set hᵢ²=2N²(2pᵢ−1)/(πc²). Read

    P = 2πm mean(sᵢ hᵢ²).

Equivalently draw with relative weight sᵢ/m and multiply the inferred squared signal by 2πm². On the aligned grids that reweighting is normalized. Each nonzero bin of the pulse has original probability 1/(2Nmw) on an enclosing interval. Therefore

    w P = π Σᵢ sᵢ hᵢ²/N = E_N.

The replay averages the measured excess 2pᵢ−1 before scaling. Averaging pᵢ first can turn roundoff at one half into a small negative inferred power. The [original frequencies](sky_clock.json) remain available for comparisons. On a frozen turn each measured excess is exactly zero.

The last equality is the independent [energy moment](mark_limit.md). At each comparison this uses all trials, including disagreement and blank answers. The replay checks every draw against the measured guide lags. Only the preparation powers and their differences from the final stops enter the two-point calculation. Absolute stop indices can exceed the largest lag.

| N=960, w=3/8, m=1/2 | Unweighted power | With the recorded label | wP |
|---|---:|---:|---:|
| Wide, earlier by 1/32 | 36.83252 | 34.53048 | 12.94893 |
| Wide, centred | 36.83252 | 36.83252 | 13.81219 |
| Wide, later by 1/32 | 36.83252 | 39.13455 | 14.67546 |

At five radii from 1/4 to 1/2 the late-to-early ratio is 17/15 as predicted by the [aperture inversion](six_marks.md). The unweighted ratio is one. Centred wide and narrow releases give Eₙ=13.81219 and 25.56284 at N=960, 13.97953 and 26.71885 at N=1280. The field limits are 14.20217 and 28.40433. Use the actual finite values for finite comparisons. A central agreement difference of about 1.91 × 10⁻⁶ at Middle separates the translated launches in ideal expectation. No such statistical precision has been demonstrated on a deposited run.

**Why that weight?** Consider scores πm mean[g(m,s) h(s)²] with no other positional or directional dependence, on enclosing intervals. Stationarity for arbitrary compact tests in the common interval implies g is independent of m there, since the score is π/(2w) times the integral of g h². A change of origin of the supplied static clock rescales (m,X,s) by λ and h by 1/λ. Invariance for arbitrary profiles forces g(λs)=λg(s). The normalization g(1/2)=1 gives g=2s. This argument requires the stated test class and transport of the time labels. Allowing w in the weight leaves a free radial factor. The homogeneous weight identity and finite sum are [checked in Lean](SkyClock.lean).

**Checks that can fail**

* At m=.45 and .55 the normalized weighted probabilities reproduce wP only after using the independently specified field gain. Freezing it at m=.5 changes P by 1/(2m)². The label sᵢ is tied to the calibrated source clock, never a global time zero. The comparison at these epochs uses a separate domain of full bins at each radius.
* At m=.5 sampling with density proportional to (ν·X/|X|)² changes the centred unweighted profile to an inverse cube, even on the finite aligned grid. Averaging the amplitudes before squaring gives zero on the centred pulse. Freezing the turn gives zero.
* Rebook the identical labels with transformed angular bin edges (x+.6)/(1+.6x), x=(s−m)/|X|. The earlier and later readings at Middle become 27.30862 and 20.71143, reversing the order. Weighting by the original-to-new bin probability ratios restores both readings. This is a change of angular sampling. A genuinely moving detector must establish its own transformation law. The uniform source-frame direction draw here and the lottery of physical respondents in the echo experiment are separate operations.

## 2b · Shortest conditional bridge to gravity on this family

Assume a smooth, common, isotropic ruler and clock response in the stated conformal chart. Suppose their first variations depend **only** on the measured P through two position-independent gains. This assumption is testable and substantial. It excludes directional moments, gradients, additional fields, changes of shift and an independent response of the apparatus. The scalar at a single empty-shell event does not supply the required extended comparison. Keep the single spherical source, common static calibration, vacuum subtraction and [empty interval](../row_27/pulse_window.md). Use only spacetime points with full support for the chosen pulse. Time-translated controls can have shorter windows.

For drive t, let A and B be the clock and length gains times E. Permit either sign, either gain zero, and disagreement. The effective line element to first order is then

    m⁻² [−(1−2tA/w) dm² + (1+2tB/w) dX²].

The two responses play the roles of the [two metric potentials](https://pubmed.ncbi.nlm.nih.gov/22084285/). This restricted family is a hypothesis for testing the reconstruction. Its time and space gains have **not** been derived from the v4 contacts.

Write r=w+tB for areal radius, h=1−r², q=√h, and use log(2m) as a chart variable. The radial metric has time coefficient −h+2tA/r, cross component r+tB and determinant −1−2t(B−A)/r. Remove the cross term locally. In static form −N²dτ²+dr²/F+r²dΩ² the changes at fixed r are

    n=δ log N=−A/(rh) up to a constant,        M=−r δF/2=B+(A−B)r²,
    D_release=r²δ(F ∂ᵣlog N)=A+2(B−A)r².

The last identity uses geodesic release on that same geometry. The extra acceleration is inward by D_release/r². This shows exactly why a source proportional to 1/w need not produce the inverse-square reading. The full prediction requires A=B=T, where T=E/(4η) with a separately established physical area coefficient η. Both zero is consistent with all the source signs.

### Route 1 · One station, three probabilities

Use the [three deadlines](three_deadlines.md) on a fixed areal rim R with a stable proper interval, allowing arbitrary common efficiency drift G. Let Lⱼ be the three log-rate slopes and Kⱼ the log slopes predicted per unit equal response A=B=1 from the blank chords. Write C=1/(Rh), Wⱼ=jz coth(jz), and

    Lⱼ = (A+B) Kⱼ/2 + (A−B) C (Wⱼ−1) + G.

For the opposite mode A=1, B=−1 the metric is conformal to the blank at w. Holding R fixed changes w by +t. The optical angular prefactor changes fractionally by −2C and the deadline argument by +C, proving the second column. The three-deadline contrast kills the last two columns and is strictly positive on the first. W₂ differs from W₁, so the other two columns separate. An independent strength comparison then tests both recovered coefficients against T. A different span and a second location are held predictions.

The inversion at Middle is sensitive. A uniform error ε in the log slopes costs up to 34,106ε in A and 28,671ε in B, at fixed design. A fractional interval drift d adds 2dWⱼ, indistinguishable at one station from efficiency and a shift Rh d in (A−B)/2. If it is common at Middle and Outer, their inferred differences in this last quantity differ by 27d/512. Independent drift requires a separate clock standard. A smooth alternative outside this family passes three rates by construction and fails the second span in the [control](test_sky_clock.py).

**Apply it to the actual [late-return control](mark_returns.md#correcting-the-losses-and-the-timer).** The v4 contact calculation uses one signed pair and a supplied hyperbolic responder lottery at z=2/75. Treat it as Middle for this diagnostic only. The blank passes and the tidal combination alone would give (A+B)/2=.62633. Yet the log slopes are 0, .00055305 and .00024551. The **second minus first** must be −.05022687 T for equal positive gains and stable interval calibration, regardless of a common efficiency change. It has the wrong sign. Full inversion gives apparent A=7.88163 and B=−6.62898. These coefficients describe a contaminated instrument. They do not measure gravity. Keeping only prompt returns gives zero response. This comparison rejects both proposed readouts for the target positive geometry under that booking.

### Route 2 · Entropy signs at one location

On small **empty** balls use the [fixed-volume expansion](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/QuantitativeSmallBall.lean#L135-L148) with the same physical metric, consistent subtraction, negligible matter term and a positive area coefficient. Take a resting frame and a tangentially moving one with four-velocity √(1+z²)e₀+z e_tan. Direct curvature evaluation, without a field equation, gives the vacuum-subtracted Einstein projections

    ρ=4(A−B)/r,      p_tan=−(A−B)(1+4r²)/r³,
    ρ_U=ρ+z²(ρ+p_tan)=(A−B)(4r²−z²)/r³.

At r=3/8, z=1, the second is −7/9 of the first. An attained entropy ceiling in both frames would require both projections nonnegative. They must vanish. This forces A=B. A two-sided rest stationarity alone also suffices. Neither sign follows from a finite area budget without saturation on these physical regions. A radial boost is a different test.

**One amplitude then remains.** For example use the [enclosing entropy difference](shell_readout.md). Proper shell volume changes by

    V = δV_shell / [4π Δ(1/q)] = (1−p)A+pB,      p=q_Inner q_Outer.

This follows by integrating M d(1/q). The weighted balance predicts V=T. With A=B this gives the full result. Conversely the equal pair gives both empty-ball equalities and the difference of the enclosing balances. Absolute stationarity needs one reference balance.

**An even weaker comparison** within the same response class uses the rest sign alone (A≥B), the one-sided shell reading V≥T and the tidal upper bound (A+B)/2≤T from three deadlines. Since p>1/2 the inequalities compress to T≤V≤(A+B)/2≤T, forcing A=B=T. [Lean](SkyClock.lean) checks these last steps. The two aggregate bounds require independent evidence. They are not consequences of the rest sign.

### What would count as a result on v4

First establish the homogeneous two-gain response on the same observers, or retain the [unrestricted radial comparison](three_deadlines.md#a-complete-optical-profile-from-repeated-deadlines). Preserve independent checks on clock and angular calibration. The [current return trials](mark_returns.md) can pass a blank through sampling and still change under scattering. A dressed signal, a field reconstructed from a larger comparison or a separate proper-area survey would have to pass the same controls. Without the physical response there is no inferred attraction, no unfitted strength and no gravitational mass assignment from this calculation.
