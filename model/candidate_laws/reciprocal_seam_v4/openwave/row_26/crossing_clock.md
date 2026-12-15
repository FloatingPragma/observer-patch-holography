# Can the contact shift itself be a shared change of distance and clock rate?

**Four frequencies discriminate the two explanations.** On the prepared colour guide the equal-speed subtraction gives .42352941186 in the symmetric channel. It vanishes for the opposite exchange symmetry and when the two-mark contact sign changes. A stationary change of ruler, lapse, common frequency origin and clock synchronization would also give zero. This separates a real scattering effect from a universal interpretation of the **entire** shift.

[Terminal signs](crossing_clock.json) · [Replay](crossing_clock.py) · [Independent checks](test_crossing_clock.py) · [Finite proof](CrossingClock.lean) · [Moving packets](../rest_reference/passage.md) · [Original two-colour pilot](../row_23/mixed_probe.md)

## 2a · What the holders compare

On the same prepared 24-home colour path, use the alternating v4 contacts of the pilot. Home 10 counts continuing writes from release. The comparisons at 11 and 12 use the aligned local counts. This is a simulated follow-up, with equal charges, zero internal flux, supplied coherent launch and stable phase and normalization across launches.

Launch f at x>0 and g at zero, using the two-site cell wave of the pilot. The latter has zero group speed. Prepare both orders fᵢgⱼ and gᵢfⱼ for i<j, each on colour orders 23 and 32 with equal signs. Also prepare the opposite relative sign. Supply separate normalized copies of the first derivatives in x of the inputs, plus the second derivative of the free f. These are finite waveforms specified before any return. On independent blank/launch superpositions record the local X and Y means at 10 and 12 or the product at 10,11 as in the pilot. Multiply by the known norm of the respective unnormalized input. No hit selection. The preparation derivative comparison needs stable relative gain.

The free wave at 10 gives the sweep phase λ from writes 0 and 2. The free 12-to-10 phase at release is 2k modulo 2π. Set E=−arg λ, v=dE/dk and W=(dv/dk)/v². Derivatives of these phases follow from the launch derivatives since the contacts do not depend on x. On each pair order subtract the initial answer times the product of free phases from the return at write two. The negative ratio of the two residuals is S. Use the two derivatives to obtain the centre shift X=−d arg(S)/dk. Write six repeats this comparison after three sweeps. The longest dependence cone fits inside the guide. A real quadrature offset on one derivative measurement spoils that agreement.

This reads the slope of the on-shell scattering phase. A finite travelling packet may have a different shift from its central slope. The [passage experiment](../rest_reference/passage.md) measures actual positions and treats bandwidth separately.

## The prediction from the exchange

The [two-colour contact](../row_23/mixed_probe.md#1--why-this-removes-the-travelling-phase) and the [ordered wave calculation](../rest_reference/passage.md#deriving-the-collision-term-in-the-action) give, in links and two-write sweeps,

    k = arg(2x²−1+2ix),    E=2 atan(1/(2x²)),     v=4x/(2x²+1),
    q=−2 dk/dx = 4(2x²+1)/(4x⁴+1),
    W=(2x²−1)(4x⁴+1)/[8x²(2x²+1)],
    S=(x−i)/(x+i),         X₁=4/[(1+x²)q].

The partner x*=1/(2x) has π−k, π−E, the same v and the opposite W. For each pair with x>1/√2 form R(x)=[X(x)−X(x*)]/W(x).

| x and x* | v | R in the symmetric trials | Predicted R |
|---|---:|---:|---:|
| 1 and 1/2 | 1.333333 | .8000000001 | 4/5 |
| 2 and 1/4 | .888889 | .3764705882 | 32/85 |
| 3 and 1/6 | .631579 | .1945945946 | 36/185 |
| 3/2 and 1/3 | 1.090909 | .5538461539 | 36/65 |

Both controls give |R| below 10⁻⁹. Numbers are expectations from rounded quadratures, with no finite-sample precision claim.

## 2b · What the subtraction removes

Allow a smooth, stationary, first-order change to a short path with the calibrated dispersion and no reflection. At fixed incident energy, a fractional spatial stretch a contributes a k to the phase per original length. A lapse change b and an additive frequency shift c require a momentum change −(b E+c)/v. A synchronization offset adds d E. Integrate along the blank path, using the same unwrapped band and constants A,B,C,D for every pitch. Differentiating the phase with a minus sign gives

    X = −A + B − D v − (B E+C) W,       R(x)=−π B−2C.

Any contribution to X depending on speed alone cancels in R too. Hence R(1)−R(2) vanishes. A stationary single gives **36/85**. This test permits an unknown common energy zero. It assumes a linear perturbation and the stated local dispersion. A change of dispersion, branch-specific reference, contact or preparation need not obey that model. No lapse was used in the actual collision.

**Every positive mixture in the stationary string class is detectable.** For n stopped marks in the compact branch take the exact fused shift

    Xₙ = (2/q) Σⱼ j/(x²+j²/4),       j=n−1,n+1.

By direct subtraction Rₙ is the sum over the same j of

    8j(j²−2)/(j⁴+4+y j²),              y=4x²+1/x².

Each j≥2 term decreases with y. For n=1 the j=0 term vanishes. For n=2 the negative j=1 term requires checking the combined difference, which equals 29088/204425. Thus every positive weighted combination gives R(1)>R(2). [Lean](CrossingClock.lean) verifies the implication for an arbitrary finite positive mixture. This assumes mean shifts or additive phases. An unresolved coherent sum of complex amplitudes need not have their mean phase derivative.

**A held test of superposed responses.** Allow the four common coefficients and two unknown weights multiplying X₁ and X₂. Three speed pairs determine these six coefficients. Their differences separate 1, R₁, R₂ by a rational determinant. The remaining three equations separate 1, v and EW after eliminating the common W term. The receipt gives the estimates and the inverse’s absolute row sums, including a maximum error gain of about 262 for the constant at fixed design. The inferred weights in the symmetric trials are 1 and 0 to 10⁻⁸. The remaining common terms agree with zero and the fourth pair is predicted within 10⁻⁹ links. Adding a synthetic common term recovers it. A third target kernel spoils the held comparison. This estimates a coefficient in a specified phase model, never a limit on physical gravity.

The distinction also occurs in [Doyon, Spohn and Yoshimura's geometric interpretation of generalized hydrodynamics](https://arxiv.org/abs/1704.04409), where effective lengths can depend on the moving excitation and speed. The calculation here uses the finite v4 exchange directly. A common spacetime requires an independent [test outside the interaction](three_deadlines.md).
