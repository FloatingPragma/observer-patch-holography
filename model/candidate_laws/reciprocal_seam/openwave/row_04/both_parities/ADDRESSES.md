# Can two source signs cover the silent address?

**Yes at exact precision, without adding a pulse or a trial to the earlier release.** Keep the starting side at the second opening private. Compare one source sign for each of its two possible starting sides. Under exact work and address preservation, two perfect signs determine the radiation response and the relative address phases on the entire four-address space. The implication is stronger than checking the field on each address separately. It requires the same channel across the two preparations.

[Input comparison](README.md) · [Replay](addresses.py) · [Derived record](addresses.json) · [Controls](test_addresses.py) · [Detector](../receiver_first/README.md)

This reanalysis uses observer 0’s complete Level 1 chart, seed 2026120113, release `20261203-electric-seams-v1`, manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. The receiver signs are simulated predictions at 14 appointments through 262145. The result adds no archive event. Read the signs on fresh copies, before either source can reopen. Each appointment is a comparison of continuing c3 and c6 records.

## Which side moved and which side holds the charge?

Write x,y for the lower ending at 21 and 32 respectively. Let i be the private starting side at 14–32. The movement reports are x and y XOR i. The [strict write](../../../electric.py) gives displacement d = x a + (y−i)b. The opposite basis signs of the two outcomes are included in the source readers. The collar carries the starting orientation. As in [private transfer](../../row_23/private_transfer/README.md), keep it, the transfer flags, private preparation record and every copy of that information inaccessible to the free process. In the specified quiet flight only the calibrated charges and fields enter the step. For an unknown process, require that after accounting for the release it acts through a single isometry on the physical addresses and radiation with a fixed environment input. No channel condition is imposed between different observation ages. A visible preparation tag defeats the inference.

| Lower locations xy | Forward displacement | Reverse displacement |
| --- | --- | --- |
| 00 | 0 | −b |
| 10 | a | a−b |
| 01 | b | 0 |
| 11 | a+b | a |

Use only ordinary transverse vacuum launches for the exact argument. In the forward orientation read X on 5–21 and ask 14–32 where its lower went. In reverse read X on 14–32 with the other partner reporting. Average over both partner answers, with no exclusion. The [two-level detector](../receiver_first/README.md#using-the-existing-two-level-pointer) obtains each X as the difference of two product means on separate copies. At count 13 the two pairs are (0.9190629931, −0.0809370069) and (0.9148549982, −0.0851450018). The differences are one to printed precision. Each sign is a setting requiring two product comparisons with this detector. The oscillator version directly counts failures.

## What the two signs force

Use the [work and support premises](README.md#why-one-vacuum-comparison-has-full-reach-in-the-exact-limit). Include the relative stationary phases and the free rotation in the target. At the same physical addresses the apparent change in stationary phase with starting side is only a common phase since −(x XOR (1−y)) = (x XOR y)−1. In coordinates with the predicted evolution removed, the unknown channel attaches an environment vector vₐₘ of norm one to physical address a and number word m. A phase is included in this vector. Given a predicted input displacement d at a, write

    ψₐ(d) = D(−d) Σₘ ⟨m|D(d)|0⟩ |m⟩ vₐₘ.

With all four addresses equally weighted the X failure probability is one eighth of the sum of squared differences of ψ across the two tested edges. This follows by projecting the corresponding bit onto the minus port. A perfect sign therefore equates the vectors on both edges. Two facts suffice for the following propagation. A silent branch returns |0⟩vₐ₀. An active branch returning |0⟩v must have vₐₘ = v for every m. Apply D(d) to both sides and use the exact nonzero coefficients proved by the six modular determinants.

1. Forward 00–10 sets every vector at 10 equal to v₀₀,₀.
2. Reverse 01–00 sets every vector at 00 equal to v₀₁,₀. In particular the two vacuum vectors agree.
3. Reverse 10–11 uses 10 at a different displacement. Step 1 already fixes every occupation there. All vectors at 11 therefore agree with the same reference.
4. Forward 11–01 fixes every vector at 01 in turn.

All four paths in the joint comparison now have one common environment vector. By linearity and continuity this proves the predicted free evolution for every coherent combination of those addresses and radiation, including an untouched reference, on this channel. The exact implication needs only these **two single-source X settings**. In that class one cannot suffice since a sign on the unexamined partner bit preserves the measured X. No global minimality is claimed. The proof uses exact detector equalities. A printed equality, especially a difference of two noisy means, cannot be substituted.

## Controls and finite resolution

Give a minus sign to every nonempty occupation at physical 00. This preserves work. The forward sign stays perfect. The reverse sign fails with probability (1−exp(−‖b‖²))/2, above **1.7405%**. In contrast a controller reading the collar can apply that same change only at the **unmoved** branch of each orientation. It passes both vacuum signs, and all the separate incident number tests on that branch. With a held incident single it fails either X half of the time. The same control on both arms of an address comparison would be unobservable.

Changing displacement can greatly amplify small errors on rare occupations. For a quantitative example retain the [162 conditional field tests](README.md#finite-precision) and add both X tests. Use exactly matched displacements, clocks and detector axes, with independent fresh trials for each setting. Use a common appointment or a common distribution of private stops. Suppose every failure probability is at most ε, averaged over that distribution.

At an active address put p = exp(−‖d‖²) and h = ⟨0|ψₐ(d)⟩ = Σ pₘ vₐₘ. Conditional vacuum failure is 1−‖h‖². Splitting the variance into the empty occupation and the rest gives

    ‖vₐ₀−h‖² ≤ (1−p)(1−‖h‖²)/p.

For a silent branch this distance is zero. Each edge bounds the root mean square difference of h across its endpoints by √(8ε) by projection. To compare two endpoint vacuum vectors add their two variance bounds in root mean square. Sum these costs along a shortest path to physical 00. For each address also take the smaller available [conditional coefficient](README.md#finite-precision) for transfer from its vacuum vector to any number word through two. The total coefficients in table order are at most **1027.239, 1358.532, 1030.258, 367.611**. The largest squared coefficient times ε bounds the average failure on any fixed superposition of the 4 × 378 input words, by orthogonality. The common radiation input and inaccessible preparation labels are essential across all standards.

If 2³⁰ independent trials **per setting** all passed, ε = 1−(0.01/164)^(1/2³⁰) would give simultaneous 99% lower retention above **98.33%** on that span. This is a sample requirement. These counts were never taken. The X tests here require the oscillator failure detector. With two product averages use confidence bounds on their difference instead. An error in the X detector requires a separate allowance from the displacement centring error in the conditional field tests.

These checks narrow the choice of detector. They leave the supplied isolation, charge, work and apparatus premises explicit. They establish no material transport or intrinsic coupling onset and change no grade.

## Replay

From the research repository run

    p=model.candidate_laws.reciprocal_seam.openwave.row_04.both_parities
    .venv/bin/python -B -m "$p.addresses"
    .venv/bin/python -B -m pytest -q -p no:cacheprovider -W error -o consider_namespace_packages=true --pyargs "$p.test_addresses"

The replay reads the two pinned derived records and the native repair columns. Add `--write` to regenerate. Divide the product means by `product_unit`, path weights by 10⁶, coefficients by 1000 and probabilities by `unit`. The small oscillator test independently checks the visibility argument on a finite truncation. The proof uses the full occupation basis.
