# Can a receiver transfer stationary price through nine holders?

**No. On both mobile guides, exact conservation of the combined stationary duration price leaves the two low lines unchanged if even one holder's vacancy question is preserved.** This settles the seven-to-nine-holder case left by the [low-price test](rim_price.md). It covers arbitrary subsets and arbitrarily high receiver prices. A single untouched binary zero-charge question suffices as well. A whole-guide exchange achieves a transfer. A pulse that pays only the [current contact price](matched_receiver.md) can act locally.

[Simulated sign frequencies](last_price.json) · [Calculation and full spectral replay](last_price.py) · [Fast checks](test_last_price.py)

## A vacancy and a second copy

Use the [mobile N and P preparations](../row_14/mobile_charge.md) on ten holders from 1557806147 to 1557806862, with 1557806145 parked on the left. Level 202 radius 7,904, release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`, supplies the wiring. The trials are simulated follow-ups. Retain fixed exterior, electric writes, parked faces and continuing local counts including waits. Compare just before A, B, C or D, at four matched records per sweep.

Use the [stationary mean F](band_cost.md) of the summed visit responses, in radians per sweep. Each visit compares the sum of electric cut squares in thirds divided by 108 and π/2 per odd exchange. The parked constant cancels within each inventory. On the two lowest lines x₁,x₂ the individual prices are stable. Supply one independent high line y on the same inventory. N uses the opposite sign under exchange of the two neutral slots. P uses the uniform vacancy order.

1. Prepare a low line x on the first guide and y on a separate copy. Choose one holder. At the agreed stop let that holder ask only whether its location is vacant, projector R.
2. On yes measure the sign of a whole-copy exchange including the electric writes. Retain no other address information. Keep both sign frequencies per **original** attempt. A miss contributes zero.
3. Repeat on the other low line. The difference of frequencies is the square of the required overlap,

       p± = (⟨x|R|x⟩ ± |⟨y|R|x⟩|²) / 2.

No relative phase between the launch copies is needed. The collective sign analyser is supplied after the stop. The comparison calibrates the lines independently of the receiver whose action we bound.

| Inventory | Smallest contrast p₊−p₋, using the better low line | High line price | Ceiling on every price | Minimum nonzero increase from the low pair |
|---|---:|---:|---:|---:|
| N | > 1.43 × 10⁻⁷ | > 13.16 | < 13.30 | > .897 |
| P | > 2.84 × 10⁻⁸ | > 12.22 | < 12.79 | > 1.108 |

The contrasts are nominal minima over all ten choices and four offsets, rounded down. The last column is the [earlier spacing exclusion](rim_price.md#a-transfer-must-copy-the-entire-spacing). All lines acquire only phases over later complete sweeps. The tests also recover the previous low-line vacancy rates by adding the two signs.

## A finite obstruction

Use precisely the [receiver assumptions](rim_price.md#a-transfer-must-copy-the-entire-spacing). The net pulse V is unitary on the full 12,600-dimensional signed colour singlet inventory and any finite receiver with price G, including controller, ancilla and memory. Require V to commute with F + G and R on this whole space. Leaving one holder untouched suffices. Agreement of one mean or one vacancy rate is a weaker hypothesis.

In a G eigenbasis each receiver block K commutes with R and shifts guide prices by a definite ω. By the low-price argument K†K acts on the two simple low lines with the same scalar λ because their R transition is nonzero. If λ is positive and ω is positive, both lines must shift, so the last column applies. Adding it to the high price exceeds the ceiling. Hence K y = 0. For the low line x with measured nonzero contrast,

    λ ⟨y|R|x⟩ = ⟨y|R K†K|x⟩ = ⟨K y|K R x⟩ = 0.

This contradicts λ positive. A negative shift already kills the cheapest line. At zero shift K itself acts by a common scalar. Thus on both lines V acts as I ⊗ W, with W unitary and commuting with G. This holds also for coherent and entangled inputs. Any sequence of separately qualifying interventions at arbitrary offsets preserves the later free [identification and split](singlet_cuts.md) and [charge profile](../row_14/mobile_charge.md) readings. No elapsed-count cutoff enters.

## Can the holder use electric charge alone?

Replace R by the binary question of zero charge. It includes both U and vacancy. Between two lines with uniform vacancy order, its matrix element is exactly the number of neutral slots times the vacancy matrix element. At each charge layout there is just one vacant choice at the selected site among two on N or three on P. Thus the earlier low-line contrast survives and the same spacing exclusion applies. On P the high line also has uniform order, so the squared contrast increases ninefold. On N it **vanishes** with the original high line. The zero-charge measurement preserves the neutral order sectors.

For N repeat the comparison with a different high line of uniform order. The new price is 12.48549926 and the zero-charge overlap exceeds .0023 on one of the two low lines at each holder and offset. Even a price above 12.42 is sufficient, since 12.42 + .897 > 13.30. The same obstruction therefore holds with no access to the distinction between an upper and a vacancy. This covers a controlled pulse that reads the chosen charge without changing it.

## Controls and scope

Without either local question the two distinct lines have zero overlap. Use the original high lines from the table and exchange the two complete guides instead. This commutes with the total price and transfers the high line to the first guide. Its mean increases by over 10.09 on N or 9.01 on P for every low input. The net exchange changes each individual vacancy question. The [half-exchange control](frozen_end.md#a-reversible-transfer-that-reaches-the-whole-guide) likewise raises the gap rate with a prepared split donor.

Accordingly ten holders are necessary and sufficient **in this class** to transfer stationary price out of a prepared high donor into the low pair. Preserving one untouched question is essential to the exclusion. Approximate conservation, a net operation that reaches every site through intermediate free motion, or a change of inventory needs another analysis. This gives neither an energetic escape threshold for the apparatus nor individual rest masses.

## Numerical conditions

Use the [spectral disk argument](slot_floor.md#checking-the-extra-lines) on the symmetric and complementary vacancy orders separately. The symmetric subspace and its orthogonal complement reduce each visit generator. A sweep degeneracy between them cannot change the result. Each eigenline price is at most the computed value plus 80r + 10⁻⁸ for the stated residual ratio r. Upward rounding the largest such bounds to hundredths gives 12.49 and 13.18 on N, 12.23 and 12.71 on P. The table uses looser ceilings.

The high trials are selected after inspection. The script reconstructs column 5114 of the joined minus-then-plus N complementary proposals and column 3535 of the symmetric P proposal, indexing from zero. Check the original four visits. The normalized sweep residual is below 9 × 10⁻¹². With the inherited assembly allowance take e = 1.2 × 10⁻¹⁰. The [N complementary](slot_floor.json) and [P symmetric](../row_14/mobile_charge.md#verification-of-the-finite-comparison) calibrations bound exact within-sector chord spacings below by d = 6.25 × 10⁻⁷ and 2.9 × 10⁻⁵ respectively, after discarding twice the trial radii. Thus an exact high line lies within √2 e/(d−e) in column norm, at most .000273 and .000006 respectively. Multiplying by 54 and adding 10⁻⁸ allows for price error since the four visit norms sum to less than 27. The computed prices are 13.17893651 and 12.22324941.

Allow 10⁻⁹ absolute error per sign probability on the numerical preparations, including rounding and all readout error. Taking square roots after subtracting twice this budget gives overlaps above .00037 and .00016. Subtract the high line norm errors and .000003 for a [low column](steady_floor.md#counting-the-lines-and-numerical-scope). Both exact overlaps still exceed .00009. For the additional N charge comparison take column 1338 of the symmetric N minus proposal. The [N calibration](steady_floor.md#counting-the-lines-and-numerical-scope) gives d = 1.58 × 10⁻⁷. Even the resulting .0011 norm allowance leaves a strictly positive contrast and price above 12.42. These are precision requirements on the calibration, with exact conservation an independent assumption.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_13
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_last_price" "$p.test_rim_price"
.venv/bin/python -B -W error -m "$p.last_price" --spectra
~~~

Omit `--spectra` to recompute only the selected readings. The optional replay repeats the full price calibration, including the two complementary sectors.
