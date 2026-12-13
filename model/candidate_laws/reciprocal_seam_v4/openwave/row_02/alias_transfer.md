# Four Level 1 return frequencies predict two Level 202 returns

**Each background separately admits five contact calibrations. Only one pair shares an exchange rate.** This test uses the first two return frequencies of holder 40 in each staggered background. It infers the magnitudes of the two electric steps independently. On a different guide, holder 1375516541 then has the following probabilities of seeing the negative report again.

| Background f | Predicted at sweep 11 | Simulated frequency | Next phase alternative |
|---:|---:|---:|---:|
| −1 | .0214856 to .0248626 | .0231735 | .0240795 to .0275192 |
| 0 | .9358970 to .9370365 | .9364670 | .0053594 to .0065805 |

The next phase alternative fits the two training frequencies in its own background. Both Level 202 frequencies exclude that alternative. The first row's competing prediction intervals overlap slightly. The actual count bank resolves the difference.

[Calculation](alias_transfer.py) · [Interval receipt](alias_transfer.json) · [Checks](test_alias_transfer.py) · [Level 1 returns](STAGGERED.md) · [Level 202 guide](GUIDE.md)

## What enters the calibration?

Use the [two Level 1 preparations](staggered.json) on 25 holders. Holder 40 counts a return at six and twelve continuing records since launch, including waits. These are the only four frequencies in the fit. The comparison assumes the contact law with a common positive exchange g, and the first contact branch 0 < w < π/2 in both backgrounds. The positive magnitudes D = |d| of the price steps can differ freely. No exchange value, electric coefficient, slope ratio, end observation or later return enters the inversion.

The [Level 202 release](guide.json) uses one lower among vacancies on 2,049 holders. Carry the **same contact parameters per matched count** to the corresponding uniform background with the same f. The price step alternates in sign on Level 1 and has a single sign on Level 202. The measured priorities give seven counts per Level 202 sweep. At count 77 ask only whether the lower is back at its origin. No pulse is applied. This is a held comparison on existing simulated records, with no claim of prospective blinding. The release histories are separate.

## How to resolve the folded phase

Let r₁ and r₂ be the two staggered home probabilities. The [interior return identity](STAGGERED.md#from-sharp-returns-to-the-transfer-rule) gives

    p = 1−√r₁,       B = 2p(1−p),
    b = ½ acos[(r₁² + B² − r₂)/(2r₁ B)].

Here p is the one-contact crossing probability. The folded angle b lies in [0,π/2]. Write β for the nonnegative unfolded angle. On the first contact branch the [one-count matrix](GUIDE.md#why-the-recorded-priorities-allow-this-comparison) gives

    w² = g²+D²/4,       √p = g sin(w)/w,
    √(1−p) exp(it) = cos w + iD sin(w)/(2w),       β = 2(D+t).

For given p and β, solve one monotone equation in t. Put

    w = acos[√(1−p) cos t],
    D(p,t) = 2√(1−p) sin t · w/sin w,
    t + D(p,t) = β/2,           g = √p · w/sin w.

These expressions also imply w² = g²+D²/4 by summing the squared sine components. As t increases from zero to π/2, w increases and w/sin w increases because sin w−w cos w has positive derivative. Thus t+D increases strictly. Its upper limit gives β < π[1+2√(1−p)]. Every candidate below that limit has a unique solution. At fixed t, D = 2w cot w tan t decreases with p for t > 0, since sin w cos w < w. At fixed β the solution t increases with p, so D = β/2−t decreases. Both g and D increase with β, and g increases with p. Thus g is bounded by the two same-endpoint corners of a (p,β) rectangle, D by the two opposite corners.

For these frequencies the permitted angles are b, π−b, π+b, 2π−b and 2π+b. The next possibility 3π−b exceeds the branch bound. Approximate exchange rates for the five alternatives are

| f | b | π−b | π+b | 2π−b | 2π+b |
|---:|---:|---:|---:|---:|---:|
| −1 | .78539815 | .82479476 | .82987814 | .97521459 | .98940186 |
| 0 | .78539816 | .81977376 | .83502732 | .96149004 | 1.00409107 |

Each interval has width below .000002. Of the 25 pairs, 24 have disjoint exchange intervals separated by more than .004. The surviving intersection is enclosed by **.7853978906 to .7853984139**. Its step magnitudes lie in **.0277757490 to .0277801050** at −1 and **.0833326117 to .0833340620** at 0. Overlap alone is only a necessary test. Taking the midpoint of the exchange intersection and each step midpoint predicts all four training frequencies within their error bands. Thus a common solution exists. The data select one pair of phase branches with a finite range of parameters. They leave each slope sign undetermined.

## Transfer, uncertainty and controls

For a sharp return on the long guide use the [two-layer reduction](GUIDE.md#why-the-recorded-priorities-allow-this-comparison). At each sweep apply two layers of rotations with diagonal √(1−p) and off-diagonal i√p, then phase exp(−7iDx) at link displacement x. Reversing D conjugates the evolution after a sign change on odd sites. It leaves these sharp probabilities unchanged. This return reduction gives no prediction of a spreading packet's location distribution.

Use [the common binary bound](GUIDE.md#precision-and-scope) of 2.594 × 10⁻⁷ per probability, rounded up. It covers all six frequencies simultaneously at 99% under the supplied independent sampling model, with 2⁴⁶ simulated trials per bank. Bound B at both endpoints and its interior maximum when needed. Propagate extrema through the cosine ratio before unfolding. The numerical calculation uses 64 bisections and pads g and D by 10⁻¹². For widths Δα of asin √p and ΔD of the step interval, the [return bound](GUIDE.md#precision-and-scope) at sweep 11 around the midpoint calculation is

    22 Δα + 385 ΔD + 10⁻¹⁰.

The tests check the inverse against the full two-site matrix at every corner and both slope signs on the native seven-count schedule. A synthetic pair with g = .72 and independent steps .043 and .104 checks that neither registered constant nor its ratio is forced by the reader. Repeating one panel in place of the other leaves multiple branches and fails the identification.

The inputs are simulated follow-ups under release `20261203-electric-seams-v1`. The Level 1 manifest for seed 2026120113 has SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. The Level 202 manifest for radius 13,952 and seed 2026120202 has SHA-256 `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`. The receipt pins both simulated count banks. This tests transfer of a relative contact price. A common energy per lower cancels. No absolute rest energy, species identity or laboratory scale follows.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_02
.venv/bin/python -B -W error -m "$p.alias_transfer" --mounted
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_alias_transfer" "$p.test_staggered" "$p.test_guide"
~~~

Omit `--mounted` for the deposited inputs.
