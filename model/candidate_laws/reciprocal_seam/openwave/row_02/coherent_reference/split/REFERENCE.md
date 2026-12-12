# What one more comparison could fix

**Under an additive model, two calibrated phase differences leave exactly one number unknown.** An independent reading for a neutral group of three colours and a double would fix it. The test below recovers two known inputs when given an extra detector. The ordinary operations cannot implement that detector.

[Rates and controls](reference.json) · [Reconstruction](reference.py) · [Tests](test_reference.py) · [Finite identities](Reference.lean)

## Separate what the readers see

Use the [split comparison](README.md) at footprint 79044661257994, release `20261203-electric-seams-v1`, run `level202-r7904`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. The archive gives a [paired weak-sign reading](../../catalogue_balance/TERMINAL.md). The held-code control below is a different preparation. These are calculated sensitivities.

Assume **only for the inversion** that each colour accrues an extra rate C, each upper or lower weak single W and a double D, all in radians per common wait above vacancy. Any interactions and field work must have independent corrections. Equal prices within each single block use the [invariant mass-operator premise](../../../../../../../paper/tex_fragments/PARTICLES_RECIPROCAL_SEAM_EXCITATIONS.tex#L686). Assume calibrated apparatus phases. The trials insert phase plates for these rates.

* On the [held reference](../../../../coupled/ELECTRIC_READERS.md) use corrected chart 30, idle and the 22−33 analyser. Hold the reference fixed. For n waits the traces entering the effect are 3c+2w and c−w with c = exp(−inC) and w = exp(−inW). The plus rate is ½ + sin(nδ)/5, with δ = W−C.
* Splitting the double without changing the charge placement gives the two correlations ½ cos(nχ ± π/6), with χ = 2W−D. This uses the coarse middle flag of the [three-contact test](README.md).

For |δ| < π/2 and |χ| < π/6 the first rate and the positive correlation at one wait suffice. Test the other sign and predict two waits. A larger range requires resolving aliases. The two triples (C,W,D) = (1,3,5)/32 and (5,7,13)/32 both give **0.51249186, 0.42499006, 0.44061252** at one wait, including all digits before rounding. Their weak prices differ by 1/8. Every common shift (k,k,2k) cancels. Conversely, equality of the two resolved differences forces precisely that shift, by `same_iff`. This is the complete ambiguity **within these three additive prices given ideal references**. A phase of the recorder can mimic χ. A reference undergoing the matching conjugate turn erases δ.

There is a direct control for the latter problem. On the code alone apply exp[−iπ(1+2q/3)/2], with q in thirds. The idle 33−44 reading changes from ½ to 0.70784610. Add the conjugate input phase to the reference. Each returned matrix entry acquires one phase depending only on the electric change left on the seam. Tracing the retained flux cancels it within every sector. All 904,320 rates over 120 charts, 157 trials, 24 blades and both arms agree within 10⁻¹². This compares possible reference settings. No reference dynamics is inferred.

## A minimal missing reading

For a further corrected price aC+bW+dD the response to the unknown shift is (a+b+2d)k. By `independent_iff`, **one additional scalar measurement is necessary and sufficient in this linear class exactly when a+b+2d differs from zero**. If its error is ε and the other two differences have errors εδ and εχ, the weak-price error is at most (ε+|a|εδ+|d|εχ)/|a+b+2d|.

There is a small neutral target. A change of c colour and w weak loads at zero change of additive hypercharge requires 2c=3w. Thus c=3k and w=2k for integer k. Five is the smallest nonzero absolute net load in this class. With at most two weak loads per owner and one per colour owner, four sites suffice for the labels.

Use the pre-split double at 1553752664 with 1553752688 vacant and an alternating colour triple at 1553752666, 1553752691 and 1553752996. The comparison blank empties the four loaded sites. Keep the partner site vacant in both. This differs from the [post-split blank](../../light_balance/support/README.md) with an upper at the partner. Both partner settings have charge zero. The same five links give 5/36 of stationary field work. To hold the restored double, park fresh ordinary service during the comparison. Otherwise it splits.

The two determinants multiply to one for every tested common chart and trial. In an **extra** ideal two-level detector compare the group and blank, including their respective fields, on a balanced input. Its two plus probabilities give cosine and sine of the relative angle by doubling and subtracting one. On the displayed phase branch subtract 5/108 radians for the stationary field over one wait of 1/3 exposure. If the corrected angle is S = 3C+D, then

    W = (S + 3δ + χ)/5.

The controls give (0.97821223, 0.64598995) and (0.80239416, 0.89819314), recovering 3/32 and 7/32. If one could price the three colours and two weak singles directly, the corresponding formula would be (S + 3δ)/5. [Earlier threshold control](../../VACUUM_THRESHOLD_SCAN.md)

The group and blank share an electric and central reading. The [paper's sector pointer](../../../../../../../paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.tex#L1040) preserves each occupation. A common pointer value does not mix them. Their loads differ by five. Every registered operation in the [coherent history proof](../README.md) has zero transition amplitude between them. A material reservoir must be included and priced. The relative phase effect used here requires a further reference. None of these controls establishes a measured material rate, a free rest clock or the electron identity.

From RER with the mounted archive and adjacent Collider, run

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_02.coherent_reference.split
python3 -B -W error -m "$m.reference" ../large-defect-collider --verify
python3 -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_reference"
(cd Lean && lake env lean -j1 -DwarningAsError=true ../model/candidate_laws/reciprocal_seam/openwave/row_02/coherent_reference/split/Reference.lean)
~~~
