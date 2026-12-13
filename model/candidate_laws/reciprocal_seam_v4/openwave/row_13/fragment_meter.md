# Can observers carry the isolated fragments’ price back to the joined guide?

**Even with two vacancies between the fragments, a conserved price on the joined guide must differ from the sum calibrated on the two isolated halves.** On every coherent combination of the six signed launches, after the count-20 split test, the root mean square difference exceeds .014 radians per sweep at the stated precision. An equivalent test uses two mean comparisons on other separated inputs and a second moment on the split itself. Matching the mean on that split alone remains possible.

[Joint frequencies](fragment_meter.json) · [Calculation](fragment_meter.py) · [Integer checks and full sweep](test_fragment_meter.py) · [Earlier support bound](first_gap.md#could-a-conserved-price-completely-separate-the-splits)

## A separate reference for the cost of two fragments

Use the [same signed ten](escape.md#one-launch-and-one-release) from 1557806156 to 1557806862 on Level 202, radius 7,904, release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. The wiring and priorities are archived. These measurements are simulated follow-ups on fresh launches with zero exterior, parked faces and four aligned continuing counts per sweep, including waits.

First calibrate a **control**. Withhold only the last exchange, on link 5 between 1557804864 and 1557804352. Retain the electric exposure in that fourth count. Each half of six holders independently releases one alternating colour triple, one lower, one upper and one vacancy. Its boundary charge is zero. The central electric reading stays zero. Each half has 120 orders, with the colour names coherent. Crossings of two colours within that half contribute the minus sign.

Use the [conserved duration comparison](../consensus/lapse.md#the-finite-action-and-a-conserved-part-of-its-derivative) on each half, **summing** the four visits. On different copies measure the squared cuts divided by 108 and π/2 times the odd frequency on each active link before its visit. Write D for the sum pulled back to sweep start. In each sweep phase block keep the compression of D. This gives the conserved fragment reading Fᵢ. It is calibrated by the four terminal means on each stationary input, allowing superpositions inside any common phase block. The script computes the stationary rays and their means from the contact generators. Supplying these preparations, their phases and the resulting coherent analyser is part of the calibration.

On the product take F = F₁ ⊗ I + I ⊗ F₂. It commutes with the independent sweep V. Product phase degeneracies do not change the sum, since an off-diagonal element of either term requires the unchanged half to agree. The numerical minimum is **3.481492** radians per sweep on this control. If both middle seats must be vacant and the electric squared sum must be 12, the mean on those sixteen directions ranges instead from **8.82124 to 11.32970**. Localization matters even here. Neither number is assumed to be an energy of escape on the joined guide.

## One more actual sweep

On the intact release at count 20 ask the [minimum-price split question](escape.md#the-price-that-the-observers-can-certify), preserving every alternative within success. Write p for its probability and y for the normalized output. On success there is one determinant per side and both sites 5 and 6 are vacant. Let U be the usual four-count sweep including link 5. Extend F by zero off the independent space, although only Fy will enter. On successful trials use the calibrated contraction B = (F−10I)/10. Each Fᵢ is between 0 and 10 because at most five swaps and four exposures to at most six cuts of magnitude three contribute, giving an upper bound of 5π/2 + 2.

Supply an interferometer with balanced arms, a bypass matched in time and phase, a success flag for B and no other arm mark. Use a common success flag on the unfiltered arm and count failed flags as misses. For each setting on fresh copies retain the following port frequencies per **original** attempt, including the split failures.

    a± = p ‖By ± i Uy‖²/4,        b± = p ‖y ± i UBy‖²/4.

The labels after and before in the receipt refer to F on the output and input side of the U matrix element. With a common phase convention,

    L = 10(a₊ − a₋ − b₊ + b₋) = −p Im ⟨y | (FU − UF) | y⟩.

The [36 input settings](escape.md#how-36-binary-frequencies-suffice) give p > .000037 and L > .028p for every mixture or coherent launch, with the errors below. The same control with V gives L = 0. A common scalar price cancels from the commutator. An unknown bypass phase could rotate the measured quadrature and must be calibrated.

**Why the bridge matters.** Write U = R V. On the two vacancies R is identity, so ⟨y|U = ⟨y|V. Therefore ⟨y|[F,U]|y⟩ = ⟨Fy|(R−I)V|y⟩. The independent sweep can bring occupants into contact. For unlike stocks the exchanged order leaves the prescribed half inventories. The retained amplitude of R is the [contact stay](../../SPEC.md#the-local-comparison) with detuning equal to the squared charge difference divided by 216. For two colours the swap mean across the two determinants is 1/3, giving 1−(1+i)/3 for R. Equal lowers, uppers or vacancies give one. This computes only the cross terms. Each norm still uses the complete unitary, counting all departures from the two halves. A direct calculation on a complex N/P input tests both versions in the full signed sector.

## What any conserved meter must report

For a Hermitian J with [J,U] = 0, unitarity and Cauchy give

    .028 < |⟨y|[F,U]|y⟩| ≤ 2 ‖(J−F)y‖.

In particular, adding any correction whose action vanishes whenever the middle two holders are vacant cannot work. This concerns its **action on those inputs**, stronger than a vanishing mean there. If ‖[J,U]‖ ≤ ε, subtract ε from .028 before dividing by two.

The difference need not be measured jointly. For a pure passing y, put μ = ⟨F⟩, σ² = Var(F), v = (F−μ)y/σ and y± = (y ± v)/√2. The contrast requires σ > 0. Each term of F acts on one half, leaving the other central seat vacant. Thus y± still have a vacancy between neutral determinant fragments, even if the two halves are entangled. They require coherent preparation with the calibrated amplitudes. Let Δ± be the difference in the separately measured J and F means on y±. Expansion gives

    ⟨(J−μ)²⟩ᵧ − σ² − σ(Δ₊ − Δ₋) = ‖(J−F)y‖² > .000196.

If all three means agree on y and y±, J must have **more variance** on y by at least this amount in squared radians per sweep. An actual test of J² requires a calibrated spectral reading of J. Randomly stopping a flight to estimate the conserved mean does not supply its second moment.

## Precision and limits

The [integer test](test_fragment_meter.py) checks leading minors after reconstructing the six-input effects from frequencies rounded to 10⁻¹³. Before errors p exceeds .0000373 and L−.028p exceeds 3 × 10⁻⁸. Absolute error δ per original-attempt frequency, including calibration and rounding, costs less than 16δ and 16(40+.028)δ respectively by row sums. Both conclusions hold at δ = 10⁻¹¹. This is a required sensitivity. The numerical diagonalizations and simulation do not enclose propagation or apparatus errors. If a separate estimate bounds the error in the implemented F on passing inputs by η in norm, allow an additional 2η reduction in the .028 bound.

The prediction concerns the post-measurement fragments, including the companion. It excludes exact transfer of the independent meter with a correction confined to occupied contacts. A nonlocal correction, a different calibration, a broader energy distribution or independently determined asymptotic separation could change the comparison. There is no identification of baryons, absolute mass or binding below a physical breakup threshold.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_13
.venv/bin/python -B -m "$p.fragment_meter"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_fragment_meter" "$p.test_escape"
~~~
