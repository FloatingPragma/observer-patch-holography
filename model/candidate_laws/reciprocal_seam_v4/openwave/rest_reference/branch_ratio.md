# Two phase shifts on the free pair

**Both branches have zero group velocity at the same cell pitch. Their measured shifts away from it violate a common square-root law.** The ratio increases between the two settings on each side, even allowing unequal nonnegative masses and an arbitrary common assignment of squared momentum.

[Terminal rates](branch_ratio.json) · [Replay](branch_ratio.py) · [Gate and spectral checks](test_branch_ratio.py) · [Finite implication](BranchRatio.lean) · [Error bounds](test_ratio_bound.py) · [Reference stability](reference_slip.md)

## 2a · What the two holders compare

Use entry 1235 of the [guide extract](spatial_inputs.json), Level 202 r13952, seed 2026120202, shot 0, release 20261203-electric-seams-v1, manifest SHA-256 da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07. The extract supplies the eight-site path, priorities and uniform electric settings. This is a **simulated follow-up on a supplied continuation** to 212 sites. Each sweep has two continuing writes, even links then odd links. This differs from the [five-write current comparison](inertia_ratio.md).

Keep one lower (5) and one neutral upper (4), both orders allowed. Start the electric account at f, −3−f alternately for the lower at the left end. Add 3 on every link it crosses to the right. The upper leaves these writes unchanged. Up to a scalar, the odd lower pays d=(2f+3)/36 per write. With g=π/4, the lower and upper turns in even, odd order are

    L = exp(−i [[g,−g],[−g,g+d]]),    U = L at d=0.

On distinct contacts use L⊗U. On one shared contact use L. The tests compare all columns on both matchings of the actual eight sites to the [registered generator](../../dynamics.py). This uses full native detuning (div=1) without compensation, intermediate projections or mode filtering.

Let x be lower position relative to holder 1370899719 and y upper position. For a trial at K=π+q use the two lower parities and signed separation y−x, 1…96 in magnitude. In ordered coordinates these are the sorted positions with the lower first for y>x and second otherwise. The upper's cell relative to the lower is floor(((x mod 2)+y−x)/2). Multiply the trial by exp(iK floor(x/2))/√5 on −4≤x≤5, zero elsewhere. Each preparation includes its matching electric writes. The finite array puts x=0 at index 106, with the original seats at 102…109. Every predecessor contributing at the centre through four writes lies inside the five launch cells for the lower. No occupied path reaches the outer walls.

For each line separately, let a be this launch at q=0 and b at the chosen shift. Supply coherent launches (a+z b)/√N_z for z=1,i,−1,−i with N_z their known squared norms before normalization. On fresh copies ask whether 1370899719 or 1370899718 holds the lower at write j=0,2,4. Sum their disjoint rates over all attempts to get p_z(j). Form

    C_j = Σ conjugate(z) N_z p_z(j)/4,
    x = arg(C₂/C₀) on the lower-frequency line,
    y = −arg(C₂/C₀) on the higher-frequency line.

Here x,y now denote the **positive increments** in radians per sweep. For a multiplier exp(−iΩ), the contrast rotates by Ω(π)−Ω(π+q). At release, reading the adjacent cell instead gives phase q relative to C₀. Both spatial and temporal checks use the same launches. The held prediction N_z p_z(4)=2/5+2 Re(z C₂²/C₀) agrees within 10⁻¹⁰ in probability. All |C_j| exceed .154. With fixed calibrated launches, 10⁻⁹ absolute error per summed rate costs at most 2 × 10⁻⁹ in C_j since ΣN_z=8. The two angles together cost less than 3 × 10⁻⁸ radians per increment, leaving room within 10⁻⁷ for the spectral approximation below.

| f | ±q | x | y | x/y |
|---:|---:|---:|---:|---:|
| −1 | .03 | .00913831 | .00913693 | 1.00015116 |
| −1 | .06 | .02206117 | .02205514 | 1.00027366 |
| 0 | .03 | .00490480 | .00489224 | 1.00256668 |
| 0 | .06 | .01527393 | .01521894 | 1.00361335 |

For Ω±=B± ±√(M±²+h) with independent constant offsets, set m=M₋, M=M₊ and take h=0 at rest. Equal h on the two branches requires δ=x²+2mx−y²−2My=0. But δ/y=(r²−1)y+2mr−2M with r=x/y. For r>1 the right side increases strictly as both r and y increase. Allowing 10⁻⁷ error per increment, at least one |δ| exceeds **5.49 × 10⁻⁸** at −1 and **3.11 × 10⁻⁷** at 0, in squared radians per squared sweep. The [rational test](test_ratio_bound.py) divides the minimum increase of (r²−1)y by the maximum sum of reciprocal y readings. Unequal masses on an exact square root give the opposite trend.

## 1 → 2a · Why these are the same two lines

On the infinite uniform repeat, centre the sweep by exp(id). At K=π independent propagation has angles π±A±B with

    cos A = Re(L₀₀ conjugate(L₁₁)) − p cos z,
    cos B = (1+cos z)/2,     p=|L₁₀|²,

by taking the two cell traces at z and π−z. Thus cos A+cos B≥2μ=Re(L₀₀ conjugate(L₁₁))+p>0 since p<½. Taking A,B in [0,π] gives cos((A+B)/2)≥μ. The maximum real part is at most 1−2μ². Changing K by q costs at most √p |q| in operator norm, since only the odd-layer lower hop crosses a cell. The [two-contact rank bound](../row_02/charged_pair/exchange.md#why-a-third-line-cannot-hide-in-this-window) applies unchanged to these L,U. Outside a correction of rank at most two the real-part bound is

    1−2μ²+.06√p+3√2 |½−p| < cos(.98).

Thus at most two dimensions occur in the centred arc ±.98. The [128-bit check](test_branch_ratio.py) propagates the proposed vectors with zero extension and every exit retained. Each unit trial has residual below 10⁻¹⁰ at its proposed unit multiplier. At q=0,.006,.03,.06 enlarge these residual disks by √p times .007,.008,.019,.030 respectively. They remain disjoint and inside the arc on the unit circle, covering the intervening pitches. Unitarity forces one simple line per disk. Transposition reverses the layer order and reflects K, preserving the spectrum by similarity. The two ordered simple angles are therefore analytic and even near π, with zero first derivatives there. Both signs of the measured shifts are checked separately. Replacing each trial's one-sweep output by its proposed multiplier costs at most twice the residual in the unscaled cell overlap, divided by five in C. The spectral angle error is also below 2 × 10⁻¹⁰ per line.

This excludes a common finite-pitch square root on the specified short phase lifts and calibrated preparations. A gap at π survives. A limiting low-pitch law, different branch-dependent clocks, and a physical relation between cell pitch and momentum are separate questions. The comparison fixes no absolute rest zero.

From the repository root run

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.rest_reference
.venv/bin/python -B -W error -m "$p.branch_ratio"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_branch_ratio" "$p.test_ratio_bound"
~~~
