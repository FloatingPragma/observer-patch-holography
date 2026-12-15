# Predicting motion and phase from two local colour scores

**On a single travelling branch the two central scores predict both the measured current and pressure. They also recover a complete temporal phase and a spatial phase.** Across twelve preparations, the largest numerical discrepancy is below 10⁻¹². A mixture with equal weights in opposite directions fails the test. The same calculation gives a mass-like invariant per unit of a measured wave contrast. Two preparations with equal normalized energy and momentum nevertheless return at different phases.

[Experiment](work_translation.py) · [Recorded probabilities](work_translation.json) · [Independent checks](test_work_translation.py) · [Impulse action](pair_ruler.md) · [Contrast measurement](work_occupation.md)

## 2a · Which records determine the prediction?

Use 288–291–290–481–483–480, indexed from zero. Level 4, seed 2026120113, release `20261203-electric-seams-v1`, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. These are calculated follow-ups on the [same colour guide](six_radii.md) with fixed exterior and a supplied start just before B, the turn on 01,23,45. A follows on 12,34. Each holder counts a continuing record on either visit, including waits. Use the all-1 word as the phase reference. The common electric phase cancels.

Prepare one marker of colour 2 among five 1s. For a pitch k per site and sign b=±1 take the unit b-branch spinor (a,h) defined below. Launch amplitudes exp(ikj)[a+(−1)ʲh]/√6 at sites j. In this notation the ratio between adjacent two-site cells is exp(2ik). The earlier [current test](../row_27/cell_current.md) used a different origin for its cell pitch. Only the central comparisons below have the required undisturbed neighbours. There is no periodic release.

On fresh copies the [local score analyser](pair_extension.md) reads an odd probability as 1−2 Pr(same colour) in one shared basis chosen uniformly from four. Read x on 23 immediately. On other copies apply the isolated 23 turn and read l,r on 12,34. Thus 290 and 481 obtain L=x+2l and R=x+2r. Use the same normalization on every launch,

    q=3(L+R),     m=3(R−L),     v=m/q,     T=1/(1−v²),     B₀=T−q/2.

The factor three is the inverse launch probability in the central cell. On the specified single branch, predict

| Independent comparison | Prediction |
|---|---|
| Signed transfer per central cell between counts one and two | v |
| Mean longitudinal pressure on 23 | m v |
| Relative amplitude upon a two-count return | f=B₀−i(T−1) |
| Ratio between adjacent cell amplitudes | z=3−2T+2i v B₀ |
| Two-visit contrast | n=q/√T |

No input k or b enters these predictions. The directions, preparations and earlier pressure results were known when choosing the checks.

* **Motion.** At 290 read the change in the probability of colour 2 from count one to count two, multiplied by three, keeping every attempt.
* **Pressure.** The B-start face momentum current is −2x. After B, on fresh copies insert only the isolated 12 or 34 turn before testing 23. Twice the sum of those two odd rates gives the [inactive face current](pair_pressure.md). Average the two currents and multiply by six for the uniform mean over sites.
* **Time.** On fresh trials prepare the equal coherent sum of the launch and all-1 reference. Measure local X and Y in the colour-1,2 plane at the two central sites. The signed means give the complex amplitudes there. Three times the inner product between the central readings at counts zero and two gives f.
* **Space.** On the ordinary launch measure the X,X and X,Y products on 290–483 and 481–480. Add i times the latter product to the former for each pair. Multiplying their sum by 3/2 gives z.
* **Weight.** Compare 2|1−f| with n. For the single-mode interpretation see [what a return port counts](work_occupation.md).

| k | b | q | m | v | Pressure | n |
|---|---:|---:|---:|---:|---:|---:|
| π/6 | + | .563508 | .252009 | .447214 | .112702 | .504017 |
| π/6 | − | 4.436492 | −1.984059 | −.447214 | .887298 | 3.968119 |
| π/4 | + | 1.267949 | .732051 | .577350 | .422650 | 1.035276 |
| π/4 | − | 4.732051 | −2.732051 | −.577350 | 1.577350 | 3.863703 |
| π/3 | + | 2.177124 | 1.425262 | .654654 | .933053 | 1.645751 |
| π/3 | − | 4.822876 | −3.157313 | −.654654 | 2.066947 | 3.645751 |

All six negative pitches reverse m and v and conjugate z. With absolute error ε per same-colour probability, q costs at most 36ε and m at most 24ε. For q>36ε the error on v is bounded by (24+36|v|)ε/(q−36ε). At ε=10⁻⁵ it is below .00085 here. Close to the uniform launch the division becomes ill-conditioned. A uniform launch has q=m=0. No velocity or weight-normalized energy is inferred there.

**Controls.** Mix the first launch and its pitch reversal without a label. The pooled q,m predict zero velocity, zero pressure and a real return. The current vanishes but the actual pressure is .112702 and the mean imaginary return is −.25. The spatial and temporal measurements can reject a single travelling branch. A second control moves the return reading to the left end where the A wait changes it.

## 1 · Why the reconstruction works

Continue only the interior coefficients for this calculation. Let S advance a spatial argument by one. In the two harmonics k,k+π write X,Y,Z for the Pauli matrices **in that basis**. Set c=cos k, s=sin k, d=√(1+s²), H=Z+sX. The spinor above has H eigenvalue b d. The two matching permutations, upcoming first, are A₀=cZ+sY and A₁=cZ−sY. Each marker turn is (I+iAⱼ)/(1+i). Thus the physical sweep is

    F = c H − i s² I,        H²=d² I.

The [wave action](pair_ruler.md) acts on the rotated amplitude yₜ=exp(−iπt/4)uₜ. Its constrained next step is L₀=(A₀−iI)/√2. For any real skew spatial stencil D commuting with the bulk wave equation, the spatial Wronskian evaluated on these steps has total

    √2 Re[(yₜ)† D yₜ₊₁ − (yₜ₊₁)† D yₜ]
       = (yₜ)† ([D,A₀]−2iD) yₜ.

The [one-site stencil](work_spatial.md) leaves an extra directed current. The [two-site subtraction](work_second.md) removes it and fixes the wall terms on the open guide. In the uniform interior this gives exactly

    D=(S−S⁻¹)/2−(S²−S⁻²)/4 = i s(Z−cI),
    M=[D,A₀]−2iD = 2s(H−cI),
    Q=2I−(1−i)F−(1+i)F† = 2(d²I−cH).

**Uniqueness in this class.** The imaginary part of M on the real site basis is −2D. Thus comparison on all complex launches fixes the real skew stencil. A single set of real launches would miss this condition. Its spatial symbol is i sin k (1−cos k), cubic near zero. It cannot be an ordinary first derivative after a change of units.

**Restriction to native histories.** A symmetry of the quadratic action need not preserve its initial-step constraint. On a pair of adjacent frames use the real symplectic form Ω(x,w)=√2 Re[x₀†w₁−x₁†w₀]. Its restriction to x₁=L₀x₀, w₁=L₀w₀ is 2 Im(x₀†w₀), which is nondegenerate. The unique projection preserving the pairing with every native x therefore has initial component i(w₁−L₀†w₀)/√2. Projecting D y gives i M y₀/2. Projecting the [centred temporal variation](pair_ruler.md#which-conservation-law-does-the-experiment-test) gives −i Q y₀/2. The two projected variations propagate under the physical step, with the origin exchanged. These are charge generators on the constrained solutions. A [finite check](work_shift.md) distinguishes their flows from actual translations.

On either branch the eigenvalues are q=2d(d−b c) and m=2s(b d−c). Hence

    m/q=b s/d=−½ ∂ₖ arg f,      f=b c d−i s².

The measured central L,R are one third of the two site contributions per unit cell occupation. The sum and oriented difference therefore return q,m. The central occupancy gain follows either by applying the two turns or by the velocity derivative. Each pre-turn active odd rate is (1−b c/d)/6, using the two shifted branch spinors. The mean pressure in the table is q−2(1−b c/d)=q v². Eliminating b,c,s gives the predictions above. This uses neither a group speed measured in metres per second nor a metric identification.

## 2b · Does the invariant give a rest energy?

For one resolved branch with positive q,

    n²=q²−m²=4|1−f|²,     h=q/n=d,     p=m/n=b sin k,
    h²−p²=1,                dh/dp=p/h=v.

The last derivative holds along the dispersion, extended continuously where necessary. There is an independent measurement of the wave contrast n. The unit on the right of the quadratic identity follows from the normalization. Each of these launches contains exactly one marker and the contrast varies from .504 to 3.968. A fixed marker count does not hold n fixed. Keeping this intensity fixed under work or collisions is a separate physical premise.

**Clock test.** Compare (k,+) with (−k,−). The two have the same h,p,v. A single temporal phase law depending on h,p with fixed offsets for the two branches would give a constant ratio of the two returns. The directly observed products f₊ conjugate(f₋) are (−7+i√15)/8 at π/6 and (1+3i√7)/8 at π/3. Their separation exceeds one. Adding whole turns cannot help. The [phase-gradient comparison](work_ramp.md) also tests how a branch changes during a perturbation.

**Length test.** If z=exp(i[α p+β_b]) for one scale α, equal-pitch opposite branches require 2α sin k+β₊−β₋ to be a whole turn. Reversing k forces 4α sin k to be a whole turn for both positive test pitches. Their sine ratio √3 excludes every nonzero α, and α=0 fails the measured pitch changes. Thus the normalized momentum does not generate those cell shifts.

**Limit of a local detector.** A fixed linear per-launch observable of bounded spatial range repeated every cell on an open band would have a two-by-two symbol Laurent polynomial in exp(2ik). Its trace if it measured n on both branches would have to be 4d. The square d²=(3−cos(2k))/2 has odd highest harmonic, impossible for such a polynomial square. This excludes that detector class in the repeated interior. A fixed number of extra local visits still gives bounded range. The argument allows a growing observation window, nonlinear estimation and interpolation on a finite set of pitches.

The comparison links a measured pressure and motion to the source-derived wave action. The observed phases rule out a direct conversion of h,p into the physical translation generators. Recovering the energy that sources a change of proper geometry requires an independent coupling law. No conversion to eV or kg or particle assignment follows.
