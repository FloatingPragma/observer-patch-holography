# Did the second GH contact last as long as the first?

**G and H can compare the two transfers with one earlier yes/no report.** Changing their colour correlation changes the interference at the return. It leaves both inferred transfers equal. Shortening just the second exposure breaks the equality. This separates a clock for an active exchange from the length of time observers spend waiting for it.

[Calculation](visit_clock.py) · [Predicted reports](visit_clock.json) · [Tests](test_visit_clock.py) · [Same launches and probabilities](../row_26/spot_metric.md) · [Initial exchange sign](../row_26/source_sign.md)

## 2a · Holders and records

Use the same nine registered holders on Level 202, release `20261203-electric-seams-v1`, run `level202-r3000`, seed 2026120202, manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. These are simulated follow-ups. Launch at cut 1 with the [central ABCDF amplitudes](../row_26/spot_counts.md), fixed compensation and tag 4 or 5. All other unmarked sites outside GH have one common colour. Since tag reports and the GH mixture are invariant under a common colour permutation, compute with colour 3. Keep each charge and flux trial separate.

G **1549354373** and H **1549354375** compare the tag at their first GH visit from cut 4 to 5 and their second from 9 to 10. Count continuing writes including waits, with alignment supplied. The launch odd probability p is 1/6, 1/3 or 1/2. On separate unmarked trials s=(p+1/3)/2. At launch the exchange sign can be recorded without changing the pooled experiment. The receipt gives conditional rates in each sign sector. Multiply by 1−p and p to obtain joint frequencies.

Write H₅ for the probability of H seeing the tag at five, and similarly for G. Use fresh matched trials for each incompatible reading. Count all attempts, including misses. For the one-bit test only, read presence at H at five and at G at ten on the **same** trial. Record J, the joint yes-yes probability. Calibrate the binary measurements and implement the first as a projection preserving the missed alternatives.

    First transfer B₄ = H₅ / G₄
    Return transfer B₉ = J / H₅
    Equal transfer predicts J G₄ = H₅².

H is empty of the tag before the first GH contact. A hit at H₅ stays there until the second contact, since the four intervening layers miss H. Then G is certainly without a tag. On the fixed tree, each colour and tag swap has the same electric price difference on that link. Different spectator words lead to orthogonal outputs. Thus each of the two one-sided inputs gives the same transfer probability at equal exposure, even for arbitrary coherent histories. This uses identical GH charge calibration on both visits and **one** tag. It needs no independence of H₅ and G₁₀.

## A second reader that can go blind

On new copies skip the early measurement. Just before GH at nine apply phase +1 or −1 to a tag at H. Let M be the average of the two H₁₀ frequencies and C their half-difference. Each phase is supplied. Resolving the two incoming alternatives gives

    M = H₉ + B₉ (G₉−H₉),     H₁₀ without a phase change = M+C.

The sign average removes their interference. Here H₉=H₅. At the central launch the numbers are

| Tag | GH flux j | B₄ and B₉ | B₉ at 3/4 exposure | C at p=1/3 | s giving G₉=H₉ |
|---|---:|---:|---:|---:|---:|
| 4 | 0 | .499996 | .308657 | +.034689 | none |
| 4 | 6 | .499370 | .308444 | +.041451 | none |
| 5 | 0 | .499046 | .308333 | +.005759 | .2817415 |
| 5 | 3 | .494063 | .306631 | −.010329 | .2700952 |

For the lower tag the two launch parities give opposite signs of G₉−H₉. Linearity gives an exact zero between them. At that lottery **M alone is insensitive to any exposure**, yet the recorded J still distinguishes the control. Alternatively weight every trial by +1 for initial odd and −1 for even. The same equation for these signed sums has a denominator above .004 at both crossings. In every panel C differs by more than .001 between the two sign sectors. Ignoring interference could misattribute a changing sighting frequency to a changing duration.

## What can be timed?

In the [specified v4 exchange](../../SPEC.md#the-local-comparison) let g=π/4, k=1 for tag 4 or 4 for tag 5. The directed GH flux in thirds changes from j to j+k when the tag crosses. The half price difference is d=k(2j+k)/216. Exponentiating the two-way comparison, with its common phase removed, gives

    ω = √(g²+d²),     B(T) = (g/ω)² sin²(ωT).

The first DG and GI transfer ratios G₄/D₃ and I₆/G₅ also match this law with initial fluxes 6−k and 7−k−j. The free visit has T=1. The changed-duration control runs the full generator for T=3/4 only on the last visit. Near one, B increases strictly with T, so equal B tests equal exposure given unchanged g and d. The duration π/ω−T has identical B outside that branch. Absolute error .0001 per probability changes either one-bit ratio by at most .00015/(.0319−.0001) < .0048, well below half the control gap .187. This is a required resolution for the central trials, without a finite-sample claim.

**2b · Scope.** The first and second appointments are five continuing writes apart. These records constrain active transfer and interference. They leave a joint change in rate and duration, the physical duration of the intervening waits, and the relation of the [information metric](../row_26/source_metric.md) to proper lengths open. There is no simultaneous propagation of a transverse field in this experiment.

Run from RER

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_27
.venv/bin/python -B -m "$m.visit_clock"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_visit_clock"
~~~
