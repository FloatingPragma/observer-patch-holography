# Can an independent echo calibrate a changing pitch?

**Yes, if the relative proper clock rates and ordinary null speed are calibrated.** In a synthetic comparison two balls have identical angular and radial phases in every band. Independent echo times distinguish their volumes using 64 shells. Allowing the local duration of a sweep to change produces a second ambiguity, even with perfect echo data.

[Readings](phase_range.json) · [Calculation](phase_range.py) · [Checks](test_phase_range.py) · [Four frequencies](../row_26/phase_volume.md) · [Two-station optical comparison](optical_spacing.md)

## 2a · Which records are needed?

Keep the frequency settings of the guide 288–291–290–481–483–480 on Level 4, release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. The guide supplies local phase calibration. All spherical paths, reflector placements and null times here are synthetic. No v4 radial echo is identified.

In the proposed survey 288 at the rim compares two reflected **nondispersive** signals from consecutive marked shells, with the same propagation family and service delays removed. Half the nearer-to-farther difference in return times, times ordinary null speed, gives a positive range increment dy. Count y outwards from the centre by reversing the order of the reflectors. Only the rim clock times these returns. At the same shells retain unwrapped angular differences hᵢ per radian and outward radial increments dzᵢ for each band of the four-frequency comparison. The markers must agree on both paths and remain static throughout a comparison.

## 2b · Recovering a radius

Let c be an unknown positive number of pitch units per proper length, common to both directions and all bands at a shell. Write qᵢ=Δψ(aw+s)ᵢ as in the [phase inverse](../row_26/phase_volume.md). With identical proper sweep durations, a=N(rim)/N(shell). The angular inverse now gives rc, a and s. For proper radial distance ℓ and area radius r,

    hᵢ = rc qᵢ,      dzᵢ = c qᵢ dℓ,      dy = a dℓ,
    r = hᵢ / (a dzᵢ/dy),     V = 4π ∫ hᵢ² dy / (a³ (dzᵢ/dy)²).

Use one band for the radius and the other two to test it. A 1% change confined to one radial band fails this comparison. An anisotropy common to every band slips through. With transverse pitch factor cₜ and radial factor cᵣ the inferred radius becomes r cₜ/cᵣ in all bands. Isotropy needs an independent check. No assumption on how quickly c varies enters the pointwise identity. Inferring a derivative from finite samples requires a separate bound.

For an exact control set 0≤x≤1, C=1+λx²(1−x²), r=xC, dℓ=C dx and c=1/C. Compare λ=0 and 2/5. Both have regular centres and increasing radii since dr/dx≥1−2λ. Every band gives hᵢ=xqᵢ and dzᵢ=qᵢ dx. At fixed a the null increments differ by C. With a=1−.06(1−x²) and s=.012(1−x²), the shell x=.5 gives r=.5375 on the stretched arm. A group delay derived from the same dispersive phases gives aψ′(aw+s) dx. Dividing by ψ′ as if c=1 and using that as the echo gives r=.5 in every band. Agreement between bands cannot detect this shared error.

## A finite test without taking derivatives of the data

Use a=1 and s=0 throughout. Take x=zᵢ/qᵢ with x=0 at the centre and x=1 at the rim. At n+1 equally spaced x values the angular readings give H=hᵢ/qᵢ=x. Supply monotonicity of H and r between stations and rim radius 1 from a separate rim pitch standard. No interior interpolation or slope bound on c is assumed.

Let eⱼ be the positive half echo across interval j, starting at j=0. Inside that interval H lies between j/n and (j+1)/n. Since r=H dy/dx, the **mean radius in x** there lies between j eⱼ and (j+1)eⱼ. By monotonicity the preceding mean bounds the entire next interval from below and the next mean bounds the preceding interval from above. Hence on interval j use

    Lⱼ = (j−1)eⱼ₋₁,       Uⱼ = min(1,(j+2)eⱼ₊₁),

with L₀=0 and Uₙ₋₁=1. The shape B=3V/(4πR³) lies between 3ΣLⱼ²eⱼ and 3ΣUⱼ²eⱼ. For bounded positive echo errors use lower endpoints throughout the lower sum and upper endpoints throughout the upper sum, with phase locations and rim radius fixed.

The [rational check](phase_range.py) differences y=x+λ(x³/3−x⁵/5) to generate 64 increments. The inverse uses only those increments and the stated survey conditions. Bounds below are rounded outwards.

| λ | Rim-to-centre half echo | Allowed B | Direct integral 3∫x²C³ dx |
|---|---:|---:|---:|
| 0 | 1 | .93126 to 1.07043 | 1 |
| 2/5 | 79/75 | 1.14515 to 1.30102 | 1.222815 |

The two ranges remain disjoint with a 1% error on **each increment** at fixed phase locations. The flat upper bound grows by at most 1.01³, staying below 1.103, and the stretched lower bound falls by at most a factor of .99³, staying above 1.111. This follows by counting the three factors of e in each term, with the cap on U reducing the upper error. A 1% bound on cumulative travel times alone would not give this precision on differences.

## What still needs independent calibration?

If τ is proper time per local sweep, the fitted frequency ratio can be (N_R/N)(τ/τ_R). Set N=C and τ=C in rim units on the stretched arm. Now a fitted from phases remains 1, and the **real** null echo dℓ/N=dx and ring optical radius r/N=x also coincide with the flat control. Yet proper volume still differs. The echo fixes optical radius hᵢ/(dzᵢ/dy) in rim units. A separate clock comparison or theorem tying the fitted a to the physical lapse is essential for proper radius. The same issue arises with uncalibrated propagation speed. This test establishes a conditional volume comparison and leaves the physical source, stress and gravity premises open.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_27
.venv/bin/python -B -m "$m.phase_range"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_phase_range"
~~~
