# Does the same tag measure the area of a light beam?

**The answer is no on this particular static interpretation.** The signal between 0 and 12 strengthens. Both short signals remain unchanged, including in reverse. A common geometric interpretation would require a lapse difference at least 7.04% where the same instrument allows at most .12%. The [entropy comparison](../row_26/prompt_balance.md) survives. It uses a calibrated information measurement.

[Six transfers](reciprocity.py) · [Receipt](reciprocity.json) · [Checks](test_reciprocity.py) · [Radial identities](exterior.md#what-two-directions-give)

## What the observers compare

Use the same [Level 1 path](../row_26/patch_charge.md#what-is-measured), manifest and preparations as the entropy experiment. On separate copies compare the tagged and blank match frequencies at first arrival, with the same twelve settings, and multiply their difference by 3/2. The long comparison averages ages as in [the original experiment](../row_26/prompt_balance.md#fix-the-instrument-before-the-trial). For each short path replace the sender immediately before the first appointment of that pair and read the receiver immediately afterwards. The other two retain their joint preparation when the sender is replaced. Each observer counts its own continuing records. These are simulated interventions. The colours of the twelve tags give no spatial bearings.

| Sender and receiver, tested both ways | Reference contrast | Uniform contrast |
|---|---:|---:|
| 0 and 16 | .500000 | .500000 |
| 16 and 12 | .500000 | .500000 |
| 0 and 12 | .208954 | .240385 |

## One falsifiable interpretation

Place stationary 0 at a regular centre, 16 at area radius a and 12 at b on the same radial line. Require b>a>0. Supply a flat reference with b★=1 and **any** a★ in (0,1). Assume each contrast Cᵢⱼ is a fixed positive gain divided by Dᵢⱼ², where D is proper transverse displacement at the receiver per launch angle at the sender. Gains may differ between directed pairs. Hold them fixed across preparations, with transparent radial propagation and negligible back reaction of tag choice. Neither flatness nor this flux interpretation follows from the records.

Use the [static spherical metric](exterior.md#the-records) with lapse N and positive y=dr/dℓ. Linearize its outward or inward null ray about the radius. The conserved angular momentum divided by conserved time energy is rᵢ sin θᵢ/Nᵢ. At zero angle the derivative of the accumulated azimuth with respect to this ratio is ∫ₐᵇ N dr/(r²y), by the null condition. Multiply by the receiver's radius. Consequently

    D₀,₁₆ = a,    D₀,₁₂ = b,    D₁₂,₁₆ = ab ∫ₐᵇ N dr/(N_b r²y),
    z = N_b/N_a = D₁₆,₁₂ / D₁₂,₁₆ .

For the centre, separation is simply radius times angle by spherical symmetry. The time coordinate cancels.

Assume on this annulus only that y≤1 and the radial Einstein contraction is nonnegative, including any background. The [radial identity](exterior.md#what-two-directions-give) gives rN′/N ≥ (1/y²−1)/2 ≥ 1/y−1. Thus N is nondecreasing. Splitting 1/y into 1 and its excess gives

    D₁₂,₁₆ ≤ (b−a) + ab ∫ₐᵇ N′ dr/(r N_b) ≤ b−a + b(1−1/z).

This is a joint check on a radius, a short distance and two reciprocal signals. It needs no assumption about matched volume, and uses no inferred mass or fitted gravitational coupling.

## A large discrepancy and a way out

Each ratio D/D★ equals √(C★/C). Exactly, a=a★, D₁₂,₁₆=1−a★ and z=1, yet b≈.932334. The inequality requires 1−1/z ≥ 1/b−1 ≈ .072577. Allow absolute errors of .0001 in every tag and blank rate, hence .0003 per contrast. The lower bound on a+D₁₂,₁₆ is at least the smaller lower distance ratio on these two paths, by convexity for every a★. Divide by the upper radius ratio b and subtract one. This still requires **1−1/z > .07049**. The upper allowed by both short directions is **below .00120**. A synthetic flat survey and a curved control with N=exp(.1r²), y⁻²=1+.4r² pass. The latter has zero radial contraction.

The pressure sign matters. At constant lapse choose a smooth nonnegative addition to 1/y supported inside (a,b), with integral weighted by 1/r² equal to (1−b)/(ab). For a★=a<b<1 this gives exactly the six inferred distances, with negative radial contraction where y<1. This example makes no claim about a matched volume or admissible matter. Alternatively, contact transfer can change with preparation while beam area does not. A region-specific entropy calibration need not apply to short paths. These comparisons exclude a joint reading, leaving [the common geometry and source](../row_26/finite_surplus.md#what-the-two-rows-still-require) to be established.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_27
python -B -m "$p.reciprocity"
python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$p.test_reciprocity"
~~~
