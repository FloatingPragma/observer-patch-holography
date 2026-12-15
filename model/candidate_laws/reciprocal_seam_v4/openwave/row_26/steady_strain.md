# Can one action price both time and longitudinal strain?

**Yes in exchange units, for arbitrary finite histories of the six holders.** The same rule gives the energy, pressure and flux readings from active pair comparisons. Its time and strain responses can be tested independently. The [six-way preparations](six_way.md) alone admit a second interpretation that fails on a held change of the total. A separate two-visit test forces half transfer if the measured balance, locality and wall assumptions hold.

[Exposure calculation](steady_strain.py) · [Exact checks](test_steady_strain.py) · [Steady source](steady_source.md) · [Local balance](pair_pressure.md) · [Earlier single-cell test](metric_contact.md)

## 2a · The observers and their controls

Use the [Level 4 guide](six_radii.md) 288–291–290–481–483–480 numbered 0–5. Release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. The equal-charge colours and exterior are fixed. A visits 12 and 34. B visits 01, 23 and 45. Each holder counts continuing records including waits. These are calculated follow-ups with supplied preparations and terminal detectors.

* On fresh copies stopped immediately before a selected visit, read the odd probability p on an active pair as 1−2 Pr(same letter) in a uniformly chosen shared basis from the [four settings](one_visit.md). Each probability includes all trials. No intermediate measurement is left on a continuing copy.
* Separately read each [local score](pair_extension.md) q with its ordered triple comparison, or twice the adjacent odd probability at an end. Use independent copies one record later. The [local equations](stress_balance.md) determine E, F and S from these scores, the active odd rates d at each site (zero on a wait) and the two faces of each site. Their units are one link and one count.

Use the sign convention hE−sS−uF for a proposed fractional time variation h, longitudinal strain s and mixed component u. Here u is twice the cross setting in [the five-holder comparison](metric_contact.md). Average over the two central holders and both visits of one sweep by assigning a weight 1/4 to each cell. For the steady measurement use equivalent copies at the [full 241 weighted ages](steady_source.md) before A. The three responses in score units are (Q,−o,0). Q is the central score and o is the wall pressure. Independent end flags and live repeats check those numbers.

| Change per unit preparation parameter | Time | Strain | Shift |
|---|---:|---:|---:|
| Six-way fixed pressure | +.02112341 | 0 | 0 |
| Six-way fixed central score | 0 | −.00495356 | 0 |
| Mirror-odd control | 0 | 0 | 0 |

Omitting the boundary term derived below gives (Q−o,0,0). This passes the first arm and fails both nonzero-channel tests on the second. The fixed-score change at t=1/2048 has magnitude .00495356/2048 in the strain channel. For instance, comparing a single outer odd change by the same-letter method costs at most 4ε for absolute error ε on each probability. Rates accurate to 5×10⁻⁷ suffice to separate that change from zero.

### A control that all fifteen matching changes miss

Write m and i for the steady middle and central odd rates. Apply the next equations to **changes**. The conserved sum changes by H=10o+4m+2i. Since Q=o+m+i,

    (Q,−o) = ((3m+4i)/5, (2m+i)/5) + (H,−H)/10.

Every six-way change has H=0. Even perfect data on this whole family would validate the displayed rule using only m and i. Its two coefficients per response are forced within that linear class because the two selective arms span both directions. The [held change of joint question](steady_source.md#2a--does-changing-a-question-change-the-total) on 291 and 483 also passes. Ask 291 and 481 instead. Difference minus sum gives H=.06846058, so the two residuals are **+.006846058 and −.006846058**. This distinguishes a boundary-sensitive response from any fixed linear price using just the two central link groups.

## 1 · One exchange derivative for every finite variation

Let the two face currents be J and K for energy and longitudinal momentum. Use Δ for a forward difference and M for an adjacent average, with subscripts t for time and x for space. A spatial difference at a site is right face minus left. Denote the signed momentum by b to avoid confusion with the measured middle rate m. The inputs from the [balance theorem](pair_pressure.md) are

    Δₜ q = −Δₓ J,      Δₜ b = −Δₓ K,
    E = Mₜ q,          S = Mₓ K,          F = Mₜ b = Mₓ J,
    E−S = 2d,          J_wall = 0,        K_wall = 2d_end.

Given arbitrary real h,s,u on the visited cells, extend all three by zero for six more visits. On faces 0 through 6 start two arrays z⁺ and z⁻ at zero. At every visit fill them by

    z⁺(t+1,j)   = z⁺(t,j+1) + h(t,j)−s(t,j)+u(t,j),
    z⁻(t+1,j+1) = z⁻(t,j)   + h(t,j)−s(t,j)−u(t,j).

Set the incoming z⁺ at face 6 and z⁻ at face 0 to zero. The arrays vanish by the end. They are arithmetic on the requested test settings. Their travel by one index per visit makes no claim about the speed of a measured signal.

Put r=(z⁺+z⁻)/2, f=(z⁺−z⁻)/2, τ=Mₓr, ξ=Mₓf and c=h−Δₜτ. Adding and subtracting the recursions gives

    h = c+Δₜτ,     s = c+Δₓ Mₜ f,     u = Δₜξ−Δₓ Mₜ r.

By the exact product rule Δ(ab)=(Ma)Δb+(Mb)Δa, each cell obeys

    hE−sS−uF = 2cd + Δₜ(τq−ξb) + Δₓ(J Mₜ r−K Mₜ f).

The time term cancels in the finite sum. Only the two wall terms survive from the spatial difference. This argument derives the same linear response for any test fields from its common scale response and the balance equations with these boundaries.

On each active edge j,j+1 give the fractional exposure derivative w the value (cⱼ+cⱼ₊₁)/2. Add Mₜf(left wall)/2 on edge 01 and subtract Mₜf(right wall)/2 on 45. Leave waits alone. Summing the last identity gives

    Σ_cells (hE−sS−uF) = 4 Σ_active w p.

For one ordered product U of the [exchange factors](price_cycle.md), vary each factor as exp[−2ig(1+λw)P], with the common electric contribution removed. P is the odd projector and the registered g is π/4. The product rule pulls each P back through the preceding unaltered visits. Thus at λ=0,

    ⟨iU†∂λ U⟩ = 2g Σ_active w p = (π/8) Σ_cells (hE−sS−uF).

For a common scale change h=s=1, u=0 in a visit the exposure derivative is one on every active link. This fixes the factor π/8 under that convention. A central time test of total weight one has one quarter of the [earlier steady profile](steady_source.md) after folding repeated visits and reflection. Signed coefficients mean some contacts shorten under the specified interpolation. The probabilities needed to read the derivative all use ordinary visits. The proof establishes a first variation with settings propagated over further contacts. It does not require a tunable release or imply an instantaneous on-site coupling.

The tests compare all 720 permutation coefficients for each of three unit pulses on every site at both origins. The coefficients are dyadic. By linearity and pulling back to the requested starting visit, those checks cover finite combinations on all colour inputs, including entangled spectators with the dynamics restricted to this guide.

### A moving check

Start before A with one colour 2 among five colours 1, in (|1⟩ ± i|3⟩)/√2 in position notation. At 290 the plus and minus preparations give respectively (E,−S,−F) = (1/2,0,0) and (1,−1/2,−1/2). The exposure comparison predicts these from active pairs during the first four visits. The independent triple detector reads q before and after A as (1/2,1/2) and (3/2,1/2). Reversing the turns interchanges the two responses. In score units the exposure coefficients have absolute sums 6, 7 and 5, so a same-letter error ε costs at most 14ε per response.

## 1 · Why the wall and locality select half transfer

For a separate necessity test retain the balance equations above and require only that L=q−b at site 2 can be measured without site 0. Eliminate E,F,S using the displayed equations. With prime denoting one visit later,

    Lⱼ′ = Lⱼ₊₁ − 2dⱼ₊₁ + 2dⱼ,      L₀ = 4d₀.

Prepare (|0⟩ ± |1⟩)/√2 at a B stop. These two preparations agree on every subsystem missing 0. The first B leaves each unchanged up to phase. Propagating L over B then A towards the left gives

    L₂(0) = 4p₀₁(2) + 2p₁₂(1) − 2p₀₁(0) + 2p₂₃(0).

Consider another partial swap cos θ I + i sin θ Swap at 12 and write R=sin²θ. The incoming p₀₁ is 0 or 1, p₂₃ is zero, and p₁₂ at count 1 is 1/4 on both arms. After A the marker amplitude difference on 01 is (1 ∓ exp(−iθ) cos θ)/√2 up to phase. The terminal odd rates are R/4 and 1−3R/4. Therefore the minus arm relative to the plus arm gives

    ΔL₂ = 2(1−2R).

Locality requires zero, so **R=1/2**. The altered θ=π/6 gives a unit disagreement and θ=3π/4 shares the half-transfer probability. The moving check distinguishes the reversed turn. Errors ε per same-letter rate cost at most 40ε in the difference. No calibration from the transfer angle is used in these sign measurements.

This is conditional selection. Replacing the wall coefficient 2 by k would change the test to (k+2)(1−R)=2. Locality by itself cannot set the angle. In the native computation the [score and force construction](pair_pressure.md) supplies the wall relation. Interpreting it as a physical impulse needs independent evidence.

## 2b · What physical calibration would have to preserve

Suppose one common physical normalization takes (q,E) to a times those readings, (b,J,F) to b₁ times and (K,S) to b₂ times. Assume a common proper duration T per count, spacing D, the same fixed volume V per cell, and symmetric conserved longitudinal stress in units with light speed one. Conservation on the moving minus preparation has nonzero changes of both q and momentum. It requires b₁=aD/T and b₂=b₁D/T.

If the simultaneous time and longitudinal scale variation above is the physical action variation in these units with ℏ=1, then V T (aE−b₂S)=(π/8)(E−S) on changes. The two selective steady arms force a=b₂=π/(8VT). Thus **D/T=1** is a testable requirement of this particular interpretation. No absolute T or V is fixed. A different propagation calibration would reject the joint assumptions.

The guide supplies neither measured variations of proper clocks and lengths nor the transverse stresses, regional correspondence and boundary response required for the [Einstein implication](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L254-L293). The measured premise here is a relation among exchange, wall and local colour records in one longitudinal description.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_steady_strain"
~~~
