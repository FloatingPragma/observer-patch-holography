# Two dark readings constrain every positive subdivision between the clocks

**The interval from the first radius to the second needs no assumption that a response is local.** On a five-address release one probe gives zero on each of two different directional readings. Together with three regional moments, these zeros force every positive subdivision to have zero *change* throughout that open interval. The inference is about a difference of stationary preparations. Neither preparation needs to be empty there.

[Receiver records](end_dark.json) · [Replay](end_dark.py) · [Exact checks](test_end_dark.py) · [Regional units](shell_signs.md) · [Clock and bearing prediction](../row_27/equal_shells.md)

## 2a · What the observers compare

Keep the same [Level 4 path](contact_clock.md) 291–290–481–483–480, indexed 0 to 4. The receipt pins its run manifest and earlier trials. The first visit A serves 01 and 23, B serves 12 and 34. Every holder counts continuing records, including waits. In |j⟩ holder j has colour 2 and the others colour 1. Subtract the all-1 word. The exterior and common electric phase agree. The preparations, aligned colour bases and terminal instruments are supplied. Every comparison uses fresh copies.

For each [receiver setting](contact_tensor.md) convert the averaged hit h to an odd rate by 4(h−5/12) for a tag or its negative for a pulse. The independent local and remote entropy slopes at the correlated reference check these signs. The [three directional weights](stress_balance.md) at 0 and ±3/5 give energy E, pressure S and flux F in the same shell units. Keep the moments of T=E−S and N±=E+S±2F. The receipt stores these three rows in that order. Mirror the experiment at B, exchanging N+ and N− to keep the orientation fixed.

The five sharp launches and (|k⟩+c|j⟩)/√2 for each k<j and c=1,i give 25 settings. Their frequencies determine every linear reading on this marker space. The tests reconstruct the operators from the rounded frequencies to within 10⁻⁶ per entry and check the turns against the native sector. Exact zeros below follow from the turns, not from rounding.

**Held launches.** Put J=reverse·A after removing the common phase. With 𝐞 the column of five ones, prepare

    D = (J³−(J³)†)/(2i) − 𝐞𝐞†/10,       W± = (I±D)/5.

These positive mixtures have trace one. J fixes 𝐞 and is unitary. The first term lies between −I and I and vanishes on 𝐞, where D has eigenvalue −1/2. Direct multiplication gives tr D=0. Both mixtures commute with J, hence with J²=BA. A reflects each. Neither input uses an earlier record of the marker address.

| Launch | Outer repeat | Inner repeat | T moments | N+ and N− moments |
|---|---:|---:|---|---|
| W+ | .7 | .675 | 3.6, 32.4, 92.4 | 6, 56.4, 176.4 |
| W− | .7 | .725 | 1.2, 15.6, 51.6 | 3.6, 39.6, 135.6 |

The change in odd rates is (0,1/5), as in the [earlier equal-shell test](../row_27/equal_shells.md). For Δ=W+−W− each channel changes by (2.4,16.8,40.8).

## Why the zeros matter

Let u,v,w,y be the four unit consecutive differences (|j+1⟩−|j⟩)/√2. Write [a] for the projector on a unit vector, Tⱼ for the turn on link j numbered from one, and z=A†y. For ball moment Dᵢ write H=5D₁−8D₂+3D₃. The [operator check](test_end_dark.py) gives at A

| Channel | H | D₂ | Dark probe for D₂ |
|---|---|---|---|
| T | 180[u] | 84[w]+36[u] | unnecessary |
| N+ | 180[u]+360[z] | 168[T₁†v]+72[z] | T₁†\|0⟩ |
| N− | 180[u]+360[y] | 168[T₃†v]+72[y] | \|0⟩ |

Indeed H selects 90 times the sum at the two ends. At the right end the before and after scores are 2[y],2[z], so the rightward flux is [z]−[y]. For both dark probes the chosen N channel gives **(0,0,30)** at the three radii. The inverse preparation is A†|0⟩ since the other turn misses the marker.

## 2b · A sufficient physical test

Assume the three measured operators in each channel are the moments of **one** radial response to unlabelled admixtures relative to the all-1 control. On every radial piece the first variation must be linear on the marker inputs. Use the [same proper-region calibration](../row_27/clock_null.md) with moment kernel (i²−x²)₊ against x²g(x) dx/2. Here g denotes ρ−p or ρ+p±2j in one transported orientation. Require nonnegative responses on 1<x<3 for **every** marker preparation against the control, including coherent ones. For the two dark probes require additionally that the corresponding inner contribution to D₂ on x≤1 is nonnegative. These are separate physical hypotheses.

The kernel of H is strictly positive on 1<x<3 and vanishes elsewhere. Any part of its response is a positive operator bounded above by H. A vector killed by H is therefore killed by each part. Thus each T part is supported on u. For N± it can initially use u and b, where b=z or y respectively.

On 1<x<2 the kernel of D₂ is also strictly positive. Its exact zero on the dark probe forces zero there on every part for that probe. The probe overlaps u with squared magnitude 1/2 and is orthogonal to b. Positivity therefore removes u, leaving **only b**. Directly,

    u†Δu = y†Δy = z†Δz = 0.

All three differences vanish on every subinterval of 1<x<2. The density, pressure and flux changes vanish there too. With absolutely continuous mass, no omitted shells and the same radial equations, m is constant there. The first two rest moments give m=2(16.8−2.4)/3=9.6. With the remaining [geometry, clock and light premises](../row_27/equal_shells.md), this yields the same predicted log-spacing and bend slopes 4.8κ and 9.6κ(√15−2√3). The open interval proof does not set endpoint values or prove these physical identifications.

**Resolution.** With H exact and the dark reading at most ε, consider a subregion in 1<x≤r<2. Its H part R has u diagonal at most 2Cε where C=5(r²−1)/(4−r²) bounds the ratio of the two kernels. The b diagonal is at most 360. Positivity bounds |tr(RΔ)| by (1/5)√(720Cε). The bound weakens at the second radius. Errors in H, positivity and the physical correspondence require separate budgets.

## A separate test for the outer interval

On 2<x<3 a subdivision can retain the cross term. Since u†Δy=i/10 and u†Δz=1/10, for each N part R one has

    tr(RΔ) = (⟨R⟩₊ − ⟨R⟩₋)/5

on the pair (|0⟩ ± exp(iφ)|4⟩)/√2, with φ=π/2 for y or π for z. Projecting the difference onto u,b proves the identity. At B reflect the end order as well as the channel. Thus any part blind to this phase gives zero. A sum of measurements each omitting one end **when pulled back to the input** suffices. The result also works on the entire annulus without the inner D₂ sign if every part passes this phase test.

The distinction is measurable. All eight early receivers agree on each phase pair. At 481 the first two address probabilities are 0 and 1/8 on both arms. After three native visits the probabilities are **1/16 and 5/16** for both phase settings. A late local reading can therefore see the two ends. Algebraically R=180[(u−i y)/√2] for N− or 180[(u+z)/√2] for N+ obeys 0≤R≤H and gives tr(RΔ)=18. The actual early receivers do not establish phase blindness for an independent radial survey.

**The phase-sensitive split can retain all three moments.** As a control on the inference, take smooth nonnegative unit bumps symmetric in s=x² within .01 of each listed centre. Assign masses to the measure x²g(x) dx/2. For T put 24[w] at .5 and 24[u] at 2.5. For either N write X for the first projector in its D₂ entry and b for y or z. Use

    .5       48 X
    1.5      (144/5)[b]
    5        R/12
    7        (60[u] + 96[b] − R/3)/2.

The last numerator is 60 times the projector on the opposite superposition plus 36[b]. All weights are positive operators. The kernels are affine on each bump. The [checks](test_end_dark.py) recover every moment exactly. The bump at 5 contributes precisely R to H, while the inner interval remains unaffected on Δ. Recover density as (2T+N++N−)/4. The total ∫x²ρ dx is 41.61 on W+ and 33.51 on W−, a difference of **8.1**, compared to 9.6 at radius two. The [independent total mass test](outer_mass.md) adds a calibration which would exclude this example. These profiles test the limit of the inference without claiming a physical realization.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$m.end_dark"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_end_dark"
~~~
