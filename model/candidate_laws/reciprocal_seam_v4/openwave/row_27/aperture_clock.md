# Three return clocks on the Level 202 fork

**H, P and R recover relative rates 1:1:1 from their own return records even if the mirrors take unknown fixed times to turn a pulse.** The comparison uses two distinct travel times and a signed signal that visits both mirrors. H can also distinguish two directions in its electric response. The conversion to proper lengths and physical transverse area remains open.

[Registration and readings](aperture_clock.json) · [Calculation](aperture_clock.py) · [Direct replay and controls](test_aperture_clock.py) · [Earlier local alias](relay_return.md)

## 2a · What the three observers record

Use H **1549354375** port 8, P **1549354416** port 8 and R **1549365868** port 10. Each in turn displaces flux by ±ε and records its own signed electric return at successive continuing writes on fresh copies. Use the [fork apparatus](fork_light.md) with matter held and one field step per write, including waits. Other stations need no synchronized launch. A mirror at port vector v applies the supplied kick ±v(vᵀq) to flux after every step. Keep each sign fixed per trial. This control can do work.

Difference the opposite launch means and divide by 2ε. For a single mirror subtract mirror off. For two mirrors average over the four choices weighted by the product of their signs. This cancels all paths missing either mirror. Keep every trial. The first nonzero contrasts are

| Returning leg | Write | Contrast at either sender |
|---|---:|---:|
| H and P | 4 | 1/2916 |
| H and R | 6 | 1/104976 |
| P and R | 4 | 1/2916 |
| Both mirrors, any sender | 7 | 1/472392 |

The [GH colour preparations](../row_26/relay_entropy.md) have distinguishable next-contact odd frequencies 1/4, 1/3 and 5/12 on separate material copies. These field results hold for all three, for the [same reason as the relay control](relay_return.md). The colours have equal charge and the held field step has no input from their correlations. No optical response to that source follows.

## 1 · Why these arrivals are distinct

The [60 fork records](fork_light.json) and 53 additional local records here come from release `20261203-electric-seams-v1`, run `level202-r3000`, seed 2026120202, manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. Only registration comes from the archive. The launches, mirrors and continuing records are simulated follow-ups.

The signed face differences at H8, H2, P8 and R10 are U−C, F−U, X−Y and Z−W. The seven face weights in order U,C,F,X,Y,Z,W are 2,1,16,1,1,3,2. **No two stations share a face.** Extended boundaries can still meet. Close every face adjacent to Z or W. With A the diagonal weights, L the seam incidence Gram and D=A⁻¹/3, the first three free transfers from flux to potential are D, TD and (T²−I)D, where T=2I−DL/3. The last expression requires only one intermediate face. Neither Z nor W touches a source face of H. All shortest legs are therefore determined without a boundary condition further out.

Use H8 and H2 in that order. The first signed transfers from H to P and R, and between P and R, are

    p = (1/54, −5/216) at two
    r = (−1/324, 67/23328) at three
    s = −1/54 at two.

All are reciprocal. A single return first gives the square of its leg. The mixed return gives twice the product around the triangle, one term per order. Extra mirror visits take additional writes. Direct evolution with both signs confirms all earlier zeros and the table.

## 2b · Separating clock rate from turn time

Let tᵢⱼ be sender i's single return from j, uᵢ its mixed return and cᵢ the duration of one local count in common units. Assume stationary reciprocal legs dᵢⱼ, additive times, the same fixed wait wⱼ per turn at j in every configuration and no cancellation at first arrival. For now subtract launch and readout delays.

    cᵢ tᵢⱼ = 2dᵢⱼ + wⱼ
    cᵢ uᵢ = dᵢⱼ + dᵢₖ + dⱼₖ + wⱼ + wₖ
    hᵢ = tᵢⱼ + tᵢₖ − uᵢ
    cᵢ(tᵢⱼ − hᵢ) = cₖ(tₖⱼ − hₖ) = cⱼ hⱼ + wⱼ
    2dᵢⱼ = cᵢ hᵢ + cⱼ hⱼ.

Here h=(3,1,3). Set c_H=1. Comparing on R and P fixes c_P and c_R. The two readings on H must then agree. This gives zero waits and legs HP, HR, PR of 2, 3, 2. Six single returns alone also admit c=(1,5/4,1), waits (1,0,1) and legs (2,5/2,2). Those predict mixed returns (15/2,34/5,15/2), excluded by seven.

A fixed extra duration bᵢ per sender leaves the rate comparisons unchanged. Ignoring it adds (bᵢ+bⱼ)/2 to inferred legs and subtracts bⱼ from inferred waits. For example b=w=(1,0,1) and legs (3/2,2,3/2) reproduce **all nine times**. The table uses exact discrete first responses. If individual times have errors ≤δ, each rate factor tᵢⱼ−hᵢ=uᵢ−tᵢₖ has error ≤2δ. A ratio measured as x/x then lies between (x−2δ)/(x+2δ) and its reciprocal for x>2δ. The smallest x is one. Unresolved sub-write rounding can destroy this calibration.

## A transverse test independent of fixed gains

H launches and reads on both ports. Its first local transfer J and leading single and mixed echo matrices E, F₁ and X are

    J = [[1/2, −1/6], [−1/6, 3/16]]
    E = p pᵀ,     F₁ = r rᵀ,     X = s(p rᵀ + r pᵀ).

Put B=E J⁻¹, C=F₁ J⁻¹. Two dimensionless readings are

    1 − tr(BC)/(tr B tr C) = 20102/511503
    tr(X J⁻¹)/(2 tr B tr C) = 8630712/170501.

The first is squared parallelogram area for the two unit responses in the J⁻¹ metric. Any common invertible input and output matrices act after division by J through one similarity. Independent nonzero fixed mirror gains multiply E and F₁ separately and X by their product, so both ratios survive.

A delayed copy of P with two extra writes and gain 1/36 matches the H8 single return attributed to R in time and strength. It has zero transverse area with P. In calibrated units the determinant of the two first echo columns for H8 launch is 23/22039921152. Absolute error ≤5×10⁻⁷ per normalized contrast preserves its sign by the determinant bound ε times the sum of absolute entries plus 2ε². It also separates each table entry from zero. These are resolution targets. Unknown mixing that varies with time or setting, or a programmable two-channel relay, falls outside this exclusion.

This constrains field transport on these observers' records. The step convention supplies the simulated timing. A shared proper clock, independent launch latency, an optical bundle with measured spatial area and its coupling to the same material variation still need physical identification.

From RER, append `--mounted` to the first command to recheck the slice extract.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_27
.venv/bin/python -B -m "$m.aperture_clock"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_aperture_clock"
~~~
