# Which impulse would the bends have to absorb?

**The colour readings determine three changes of direction.** The same exchange action gives an exact vector balance on the [folded survey](../row_27/folded_guide.md) if the momentum is assigned to each link during its visit. Assigning it to the holders at the ends of visits instead fails a local comparison. The impulse below is the reaction a physical guide would have to supply. No support has yet been seen to recoil.

[Match rates and changes](bend_action.json) · [Calculation](bend_action.py) · [Checks](test_bend_action.py) · [Scalar identities in Lean](BendAction.lean) · [Longitudinal action](steady_strain.md)

## 2a · Follow one signed change

Use the Level 4 follow-up on 288–291–290–481–483–480, numbered 0 through 5. Release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. Hold the exterior and equal charges fixed. Count continuing records including waits. Start at t=0 before B on 01,23,45. Alternate with A on 12,34. One marker |j⟩ means colour 2 at j among five colours 1. Supply two matched preparations

    (|0⟩ ± v)/√2,       v = (0,0,−1−i,1−i,3+i,1+i)/4.

With the common electric phase dropped, v = (BAB)†|5⟩. This specifies a preparation, with only forward contacts after launch. Record the plus result less the minus result. Changing v to iv is the null control. The arms have identical initial marker probabilities. They differ in a coherence.

At each stop take fresh copies. In one uniformly selected common basis from the [four settings](one_visit.md), a match rate c gives odd probability 1−2c. Read the active odd probability p at each holder, zero on waits. Separately, at an interior holder apply its isolated active turn and read the odd probability on the other edge. Add twice this second rate to p to get the [local score](pair_pressure.md) q. Each end uses twice its edge's odd probability, which the preceding B preserved for a wait at A. These are supplied terminal comparisons. No intermediate result is left in a continuing trial.

Orient each edge e from left L to right R. Use the [energy current](stress_balance.md) Jₑ=0 when active and Jₑ=(q−p)ᴸ−(q−p)ᴿ when inactive, with zero outside. The only changes through these visits are

| t | δq before visit | δJ during visit | δp on every active edge |
|---|---|---|---:|
| 0 | 1/2 at 291 | 1/2 on 12 | 0 |
| 1 | 1/2 at 290 | 1/2 on 23 | 0 |
| 2 | 1/2 at 481 | 1/2 on 34 | 0 |
| 3 | 1/2 at 483 | 1/2 on 45 | 0 |

At t=4 the score change is 1/2 at 480 only. All changes vanish on the quadrature control. For instance at t=1 the isolated comparison for 290 has odd rates 1/4 and 0. An ordinary active reading at that time gives 1/8 on both. This is transport of a signed comparison. Both preparations already extend across the guide.

## 1 · An exact staggered balance

At any stop with a preceding visit form the vertex reading

    Tⱼ(t) = qⱼ(t) − pⱼ(t−1) − pⱼ(t).

For every three-colour input on the path,

    qⱼ(t+1) − qⱼ(t) = J_left(t) − J_right(t),
    Jₑ(t) − Jₑ(t−1) = T_L(t) − T_R(t).

The first identity is the energy balance. If e is inactive now, the preceding p's on this edge agree and cancel, and its preceding current was zero. If active now, its current p's cancel. The preceding inactive transfer exchanged the two values of q−p, keeping the preceding p as the subtracted value on each side. This gives −Jₑ(t−1). The test checks the second identity at both origins in all 720 permutation coefficients. At a steady comparison Tⱼ averages to the [same wall pressure o](steady_source.md) at every holder, since q averages to o plus the two incident active readings over the sweep.

**Independent action check.** Use only the active rates at stops 0 through 9. For the [finite exchange derivative](steady_strain.md) in score units the three settings h,s,u read hE−sS−uF. With σ=+1 for active on the left and −1 otherwise, extended through waits, q=E+σF. Thus h=1,u=−σ reads q. Subtract the two bare p terms for T. On an inactive edge take u=−2 at its left holder to read Jₑ=2F. All other settings are zero. The code combines these coefficients with the full wall correction. It recovers the table and T separately on each arm without the isolated comparisons. The contact exposures are mathematical variations, evaluated with unmodified rates.

## 2b · Lift the current to the recorded directions

In chart units the successive displacements dₑ=x_R−x_L are

    (a,−b), (a,−b), (a,b), (−a,b), (−a,0),
    a²=(1+1/√5)/2,      b²=(1−1/√5)/2,      a,b positive.

Take a common duration of one per count. Require total momentum in these units to be the change of the first energy moment Σ xⱼ qⱼ. Summing energy balance gives Σ dₑ Jₑ. Within the class of fixed vector gains on separate edge currents, **each gain is forced**. The pulse and its reflected launch isolate every edge, including 01. The comparison uses the measured displacement, including the shorter last link.

Put Pₑ(t)=dₑ Jₑ(t), at the link midpoint during the visit. On a link the change of P between successive visits is dₑ(T_L−T_R). In the sum over links this leaves the required impulse **on the material** at each stop

    Rⱼ(t) = (d_right−d_left) Tⱼ(t),

taking an absent displacement as zero. Each link force is along that link. This is one local assignment, obtained by attaching each T to its own vertex. Integrated momentum alone need not fix the distribution of support forces.

| Stop | Holder with changed T | δT | δR in the chart |
|---|---|---:|---|
| 1 | 290 | 1/2 | (0,b) |
| 2 | 481 | 1/2 | (−a,0) |
| 3 | 483 | 1/2 | (0,−b/2) |

**A held length test.** A putative stress charging the same amount per fractional stretch of every link would give dₑ/|dₑ|² in place of dₑ for the force coefficient. The first four links cannot distinguish these prescriptions. On the last, the independent active readings give δ(T₄−T₅)=1/2 at t=3. The current changes from zero to 1/2 in contrast. Its inferred x momentum changes by −a/2. The inverse-length prescription predicts −1/(2a), a discrepancy above .1624. This tests compatibility of the two calibrations. The exchange law does not physically stretch a link here.

For absolute error ε per match probability the active coefficients have absolute sum at most 11 for each T, costing at most 44ε in a contrast. Each J contrast costs at most 16ε by the isolated comparisons. On the last link the preceding current is identically zero. Thus ε=.001 gives a combined error at most (16a+88/a)ε below .118 at fixed survey and turn calibration.

## One finite action for virtual displacements

For arbitrary finite settings all these readings are linear combinations of derivatives of the **same** ordered exchange product. Pad it with unchanged visits for the last requested reading. In score units divide the negative phase derivative by π/8. Consider test shifts τⱼ(t) of time, Xⱼ(t) of a holder, and Yₑ(t) of a midpoint. Take finite support away from the temporal endpoints. Use the following linear combination, summing over all indicated sites, links and stops.

    Σ qⱼ(t)[τⱼ(t)−τⱼ(t−1)] + Σ Jₑ(t)[τ_R(t)−τ_L(t)]
    − Σ Pₑ(t)·[Yₑ(t+1)−Yₑ(t)]
    − Σ dₑ·[T_L(t)(Yₑ(t)−X_L(t)) + T_R(t)(X_R(t)−Yₑ(t))].

The two time terms cancel by energy balance. The Y terms cancel by the link momentum balance. What remains is exactly **Σ Rⱼ·Xⱼ**. For an affine spatial variation with the midpoint following both ends, each half-edge work uses one half of the change in |dₑ|²/2, hence the length dependence in the held test. The finite calculation checks each independent shift on both arms. These identities give a candidate response to virtual settings. Which real strain and clock perturbations implement them is open.

## A conditional extension to two measured heights

Take the [survey comparison](survey_kernel.md) with L≈−.32143828 and U≈.06270777 relative to the guide. Suppose a common profile translates **every** holder, link midpoint and support to the same two planes, with no exchange between planes. Normalization and zero first height moment force the weights

    w_L = U/(U−L),      w_U = −L/(U−L).

Allocate these fractions of q, T, J and R to the respective planes. Each displacement between adjacent holders stays the same within each plane. Both local balance laws therefore hold separately. The support impulses sum to the original ones, and their height contributions to torque cancel. This is a candidate assignment of the one set of records. The two inferred channels are proportional on every source change.

**One action.** For each plane take independent coefficients multiplying q, T and J, including any vector contractions in the virtual displacement formula. Average each coefficient over the two heights *before* computing exposure weights. By linearity the resulting single exchange derivative equals the sum of the two spatial responses. The function `two_planes` takes coefficients with axes height, stop and holder or edge. The test uses distinct settings on each plane, then compares three common fields on the actual pulse and a second choice of heights. The construction covers additive linear tests of the stated point and midpoint readings. It supplies no independent dynamics transverse to the guide.

**A separate prediction.** At either central holder the unit ball weight (1−distance²)₊ sees only that holder's contributions because every other horizontal separation is at least one. The weighted fraction is 1+LU≈.97984332. The linear height field z vanishes in the mean. A quadratic lapse test with fractional variation z² instead samples −LU≈.02015668, the complementary fraction. The two normalized time responses on the matched pulse at t=1 or 2 are therefore .48992166 and .01007834 in score units. A comparison of clocks at different heights would have to establish such a lapse variation independently.

With midpoints fixed, give the holders a virtual displacement z² times a unit vector. At t=1 along y, and at t=2 along x, the respective work contrasts from the same action are **+.01059699 and −.01714629**. A support reacting only at the original height zero does zero work under this test. It cannot balance this assignment without additional stress connecting the heights or an alternative distribution of reactions. The signed colour data identify the coefficients under the supplied survey and profile. They do not establish displaced supports or the physical variation.

## Why the placement matters

Try instead an instantaneous momentum M₂(t) at 290, read from any comparison on holders 1 through 4 at the given stop, with no history or preparation label. Impose the direct centred symmetry rule

    M₂(t)+M₂(t+1) = d₁₂ J₁₂(t)+d₂₃ J₂₃(t).

Add this equation at t=0 and 2 and subtract it at t=1. The remaining left side M₂(0)+M₂(3) cannot change. The two launches have identical reduced comparisons away from 0 at entry, and away from 5 at exit because BAB sends v to |5⟩ and the other branch is orthogonal to it. Yet the right side changes by (d₁₂−d₂₃)/2 = (0,−b). At 481 the corresponding discrepancy is (d₃₄−d₂₃)/2 = (−a,0). If both endpoint comparisons are exact, a uniform error in each scalar symmetry equation on each arm must be at least b/6 at 290 and a/6 at 481 by the [finite error bound](BendAction.lean). The straight equal-link control has no such discrepancy. This excludes the instantaneous rule even for arbitrary local readout functions. A history, extra support variables or a different discretization can change the test.

The staggered reading gives a conserved exchange balance **including required reactions**. A physical use in the [Einstein premises](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L254-L293) still needs independently calibrated displacements, durations, support responses and the remaining spatial stresses. There is no measurement of gravitational acceleration in this comparison.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$p.bend_action"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_bend_action"
cd Lean && lake env lean -DwarningAsError=true ../model/candidate_laws/reciprocal_seam_v4/openwave/row_26/BendAction.lean
~~~
