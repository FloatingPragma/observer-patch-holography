# A colour-dependent electric signal and a fixed pilot

**Three receivers can separate a change in what the charge emits from a change in how the field travels.** Changing a colour correlation changes the signals at P and R after six material contacts. P predicts the change at R with ratio −1/6. An independent signed pilot has the same transfer in every arm. A second reflection also separates the mirror waits from the sender delays of the [three-clock test](aperture_clock.md), conditional on a local timing calibration.

[Calculation](aperture_delay.py) · [Readings](aperture_delay.json) · [Independent path sum and controls](test_aperture_delay.py) · [Earlier two-stage detector](../../research/observer_clock/RECEIVER.md)

## 2a · Compare the same colour preparations

Use the [Level 202 fork](aperture_clock.json), release `20261203-electric-seams-v1`, run `level202-r3000`, seed 2026120202, manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. D, G, H and V are 1549354381, 1549354373, 1549354375 and 1549354372. Here V names a holder. The archive fixes the ports and priorities. All trials are simulated follow-ups.

Use the [GH lotteries](../row_26/relay_entropy.md) with independently uniform D. The probability w of distinct GH names in the same colour basis is 1/3, 2/3 or 1. Add a lower, label 5, at V on H8. Select only the path DG, GH, HV for [v4 release](../../SPEC.md#the-local-comparison). Its contacts have reciprocal priorities 10, 11, 35. Start with zero internal flux and a [common compensating exterior](early_pilot.md#enrolled-contacts-and-electrical-closure). Each observer counts continuing records including waits. After DG the GH odd fraction on separate copies is s=1/6+w/4 as before. Subsequent contacts differ from the nine-holder experiment.

Repeat the three visits twice, keeping the exterior fixed and taking no intervening reading. At the stop read the electric changes directed from H to G and V in thirds. They are (0,0), (0,−4) or (4,−4) according as the lower is at V, H or G. DG still reads zero. Keep every outcome.

Hold the final charges fixed for the second comparison. Use the measured changes as initial electric differences in the [retained free field step](../../../reciprocal_seam/SPEC.md#electric-seams) with zero initial magnetic difference. Compare against the unaltered preparation. The handoff, continuing records and matched starts are supplied. No simultaneous radiation and charged evolution is used.

| s | Mean H→V | P8 at field write 2 | R10 at field write 3 |
|---:|---:|---:|---:|
| 1/4 | −3.261146 | .018593200 | −.003426261 |
| 1/3 | −3.242457 | .018477837 | −.003407034 |
| 5/12 | −3.223768 | .018362475 | −.003387806 |

P is 1549354416 and R is 1549365868. The mean H→G is .996188700 in every arm. Holding the entire release idle or replacing the lower by another colour produces zero electric change. The charged trials also agree on the electric distribution through five visits.

### Why the sixth visit distinguishes the arms

Put x=16/108, g=π/4 and ν²=g²+(x/2)². The amplitudes to stay and to exchange from zero on a colour–lower link are

    a = exp(−i(g+x/2)) (cos ν + i(x/2) sin ν/ν)
    b = exp(−i(g+x/2)) i g sin ν/ν.

For the lower to end at V it can stay twice or depart at three and return at six. Pull out the common colour turns DG, GH, DG. On the remaining GH colours the alternatives sum to

    a² T_GH + a b² exp(−2ix) I,      T = (I+i Swap)/(1+i).

The second path pays the idle HV electric phase at four and five. In the first path GH carries two colours at five. In the second it must leave the lower at H. The three common turns give odd weight 3/8−w/16 by the [finite colour sum](test_aperture_delay.py). For the even and odd components the two return probabilities are .264140846 and .039875673. Reaching G has probability |b|⁴ independent of w. The direct release agrees within 2×10⁻¹⁴. Dephasing the two paths at three erases this distinction. In the control x=0 both return probabilities are 1/8.

### Hold the propagation test separate

H0 has signed incidence −(H8+H2). When comparing two preparations the mean H0 change cancels. The free update starts with a magnetic kick −1/3 times the face incidence of the electric change. Thus for a change J in mean H→V the first differences at P and R are −J/162 and J/972 by the [two calibrated transfers](aperture_clock.md). In increasing s order the adjacent changes are −.000115363 and +.000019227. This directional comparison needs calibrated relative gains.

On fresh copies add an independent unit flux pilot with either sign along H8 at the handoff. Its half-difference at P and R is **1/54 and −1/324** for all three sharp outcomes. H2 gives a second, independent comparison. Linearity fixes every pilot transfer with these held charges and this chart. The background changes, while this propagation experiment sees no change of speed, bending or gain.

For two arms let B be the background difference against the unaltered launch and L the H8 pilot response. A common scalar rescaling of a fixed background and pilot requires B₁L₂−B₂L₁=0. The table excludes that explanation at both receivers with error ≤.000003 per contrast. The determinant changes by at most that error times the sum of the four absolute readings plus twice its square. This tests fixed preparations and detector settings. It leaves changes outside the probed responses unconstrained.

## 2b · Recover a sender delay from one more reflection

In separate trials at H8, P8 and R10, release just that one link with sender colour 1 and opposite lower 5 for one contact from zero flux. The sender reads a local change at the handoff, mean −1.996185061. Its timing gives a zero-length control if the launch mark and electric readout share the same latency as the echo apparatus. Divide returns by this mean. The electric launch multiplies the old leading flux responses by −1/3.

Use the same supplied mirrors as in [the first clock test](aperture_clock.md). For signs ± and off, measure the odd half-difference and the even half-sum less off. The first even echo requires **two** turns at the same mirror. Between turns the mirror's own kick reaches its port after one write, with coefficient 1/2, 2/3 or 5/18 at H, P or R. These also equal three times the fractional fall of the local electric jump at one. With unit mirror gain each is the ratio of leading even to leading odd returns. The measured even onsets are five for HP and PR, seven for HR in both directions. Absolute error ≤3×10⁻⁷ per normalized contrast separates every leading odd, even and mixed term from zero on this discrete clock.

Use the earlier notation for rate cᵢ, odd onset tᵢⱼ, mixed onset uᵢ, hᵢ=tᵢⱼ+tᵢₖ−uᵢ and extra turn wait wⱼ. Allow a common additive sender delay bᵢ per trial. The rate ratios still follow from comparing cᵢ(tᵢⱼ−hᵢ) on the same mirror. Write vᵢⱼ for the even onset. With the local one-write self response and the same wait at each visit,

    cᵢ(vᵢⱼ−tᵢⱼ) = cⱼ + wⱼ
    cᵢ(tᵢⱼ−hᵢ) = cⱼ hⱼ + wⱼ − bⱼ
    2dᵢⱼ = cᵢ hᵢ + cⱼ hⱼ − bᵢ − bⱼ.

Both senders at each mirror agree. This gives zero waits and delays and legs 2, 3, 2 in H counts. The [earlier alternative](test_aperture_clock.py) with waits and delays (1,0,1) has the same odd and mixed times but predicts an extra write for every even return through H or R.

Longer tours visiting distinct consecutive stations alone cannot remove the ambiguity. Subtract (ℓᵢ+ℓⱼ)/2 from every leg and add ℓᵢ to both the sender delay and turn wait at i. The changes cancel on every closed tour within the allowed timing range. A free self delay could absorb the same shift. Thus the local one-step calibration matters. The result uses the supplied field clock and instrument schedule. Physical elapsed time, proper distance and a gravitational response of the pilot remain open.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_27
.venv/bin/python -B -m "$m.aperture_delay" --mounted
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_aperture_delay" "$m.test_aperture_clock"
~~~

Omit `--mounted` to use the deposited priorities.
