# Can the two bearings and one clock baseline share a static horizon?

**A stationary de Sitter patch centred on observer 0 cannot reproduce these histories exactly with equal proper time per entry at both ends.** The directions of two reports require a distant station whose clock runs below 80% of the central rate. Reciprocal timing then requires that station's mean proper duration per entry to be below 79.7% of the centre's. Grant even one more possible causal connection and both proposed horizon areas work with equal proper counts on the entire selected order.

[Seven histories](../slice202/ranges.md) · [Two reports](expansion.json) · [Rational checks](optical_patch.py) · [Receipt](optical_patch.json) · [Direct ray test](test_optical_patch.py)

## What was measured

Use the [same four receivers and two home reports](expansion.md#the-observations) as the comoving test. They belong to the registered v4 primary, Level 202, radius 13,952, seed 2026120202, release `20261203-electric-seams-v1`, manifest SHA-256 `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`. C is observer 0, offset 1597151118. N₁, N₃ and B are 1597151106, 1597151113 and 1565594273. Each counts from its own home record. The same initial loads arrived at these counts.

| Origin | Load | C | N₁ | N₃ | B |
|---|---:|---:|---:|---:|---:|
| R, 1548243015 | 2 | 2939 | 2938 | 2938 | 6665 |
| S, 1451666023 | 1 | 2938 | 2937 | 2939 | 6556 |

The [dependency theorem](../../../../../Lean/Geometry/ObserverReceiptShells.lean) gives a threshold D = 3728 in each direction between C and B. The suppliers N₁ and N₃ have thresholds 1 to C and D−1 to B. In the covered histories an entry precedes another exactly when their index difference reaches the threshold. This includes consultations. These are order measurements. No light ray or physical clock was identified by extracting the reports.

## Test one joint interpretation

Ask if this order is **exactly** causal accessibility with the receivers held at fixed positions in one static vacuum patch. Put C at its centre. Use C's equal proper ticks and unit light speed. Allow arbitrary home epochs, arbitrary increasing clock lists elsewhere and arbitrary positions and times of R and S. This test has different worldlines from the [expanding comparison](expansion.md).

In the [static prescription](census.md#a-test-on-one-shell) let ρ be the horizon radius. Write the areal radius as ρ tanh(z/ρ). Dividing the static line element by the positive factor sech²(z/ρ) leaves

    −dt² + dz² + ρ² sinh²(z/ρ) dΩ².

Thus light travel time is hyperbolic distance, and proper clock rate at optical range z is sech(z/ρ) relative to C. Write k = 1/ρ. For any two rays of lengths d,r and directions e,f at C, their endpoints have separation s satisfying

    cosh(ks) = cosh(kd)cosh(kr) − (e·f)sinh(kd)sinh(kr).

This follows by representing a ray endpoint as (cosh(kr), f sinh(kr)) on the unit hyperboloid and taking the time component in the other endpoint's rest chart. The directions below are inferences under this prescription.

### The long timing baseline

Let d be B's optical distance. B at count j has central coordinate time j+σⱼ. At both j = 3728 and j = 10224 we can compare C's entries at j±D and the two entries one closer. The outer pair brackets B causally, the inner pair is incomparable with it. Hence

    D−1 + |σⱼ| < d ≤ D−|σⱼ|.

Both offsets have magnitude below half a tick. Over 6496 B intervals the mean elapsed coordinate time per entry differs from one by less than 1/6496, even if individual intervals vary.

### The two directions require d/ρ > .7

Suppose kd ≤ .7. For either report let a,b be its receipt counts at C,B. If its time is t, incomparability with C's home gives t < r and first reception gives a−1 < t+r ≤ a. So r > (a−1)/2. B(b−1) lacks the report but follows C(b−1−D). Consequently

    0 ≤ d+r−s < a−b+1+D = m.

Here m is 3 or 111. Subtract the cosine rule from cosh(k(d+r)) and bound the difference by km sinh(k(d+r)). This gives

    1+e·f < m [k coth(kd) + k coth(kr)].

For either length use its lower bound l, then k coth(kl) ≤ 1/l + lk²/3 by expanding (1+x²/3)sinh x − x cosh x in nonnegative coefficients. Using k < .7/3727 gives

    ‖e+f_R‖ < .078,    f_S = −λe+w,    w ⟂ e,
    0 ≤ 1−λ < .113,    ‖w‖ < .4602.

We also need the error in using a bearing over a short baseline. Along any unit ray from C let h(y) be the distance back to a report. Differentiating the same cosine rule gives h′(0) = −f·direction and h″ = k coth(kh)(1−h′²). Distance is 1-Lipschitz, so the second derivative lies between zero and k coth(k(r−1)) for 0 ≤ y ≤ 1. At S the maximum linearization error is below .0004. Only the lower tangent bound is needed for R and B.

Put n = 2938. Let u,v be the radial vectors of N₁,N₃, of lengths P,Q. Their times at counts n−1 and n are n−1+α and n+β respectively. Adjacent C entries give P,Q ≤ 1, α ≤ 1−P and β ≥ Q−1. N₁(n−1) precedes B(n−1+D−1), which is incomparable with C(n−1). The lower tangent bound for distance to B gives e·u > α. R reaches N₃(n) but misses C(n), so −f_R·v < β and e·v < β+.078Q.

S reaches N₁(n−1) but misses **that very N₃(n)**. The travel time difference must exceed 1+β−α. Applying the short baseline bounds to the two paths gives

    1+β−α < λ(e·v−e·u) + .4602(P+Q) + .0004,
    1 < .113(2−P−Q) + .078Q + .4602(P+Q) + .0004 ≤ .9988.

This proves the required curvature inequality without matching any clock gains away from C. Combining with the timing baseline forces B's mean proper duration per entry below

    (1+1/6496) / (1 + .7²/2 + .7⁴/24) < .797

in central ticks. A calibrated mean at B of at least .797 would exclude this entire decoding. Under equal proper durations the timing baseline alone instead requires cosh(kd) < 1+1/6496, hence kd < .018. Absolute seconds never enter.

## One possible earlier connection changes the answer

Keep every record. Permit S to have been causally accessible at N₃(2938), one entry before its first recorded arrival. Use the [supplied nine positions](expansion.json) in thousandths as radial vectors in the optical metric. Supply equal proper ticks and simultaneous homes for this existence control. For **every** ρ ≥ 10⁷ central light ticks the resulting causal order on the 86,528 events differs by exactly that one extra relation.

Each position has radius below 4000. For each of 21 receiver pairs and 14 report-to-receiver pairs the Euclidean distance lies strictly inside its required interval (threshold−1, threshold) with margin .0015 after the single adjustment. Put x = 4000/10⁷. Optical distance is at least Euclidean distance. Along the Euclidean segment the transverse length stretches by at most sinh(x)/x, so the added distance is bounded by 8000 x²/[6(1−x²)]. The static coordinate stamp at count j exceeds j by at most 13952 x²/[2(1−x²)] since its clock rate is the local sech. The errors in two stamps have the same sign, so their difference obeys this same bound. Adding the length error gives less than .0015. These series bounds cover every emission and reception in the prefixes. The two distinct home events are simultaneous in the control.

Using [the census calibration](census.md), both the proposed horizon and the fourfold-area rival are within this range if one proper tick is ℓ/c. The comparison cannot decide between them. The exact interpretation fails because it equates missing dependencies with inaccessible events while also imposing specific worldlines and clocks. It gives no physical bound on Λ and does not test gravitational deflection by an independently weighed mass. The [horizon implication](../../../reciprocal_seam/openwave/row_28/static_cap/README.md) still needs a calibrated area and a late observer with the relevant causal boundary.

## Replay

From the repository root run

```sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_28
.venv/bin/python -B -m "$p.optical_patch"
.venv/bin/python -B -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_optical_patch"
```

The checks use the pinned two-report extract and seven-history thresholds. The independent test computes first possible arrivals from every recorded epoch using a half-angle distance formula at three control radii. The [input replay](expansion.md#replay) can verify the original journals.
