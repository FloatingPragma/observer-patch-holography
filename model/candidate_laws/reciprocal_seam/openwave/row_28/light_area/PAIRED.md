# Can either receiver stand in for a whole-screen average?

[Using the full port survey](../action_area/patch/FILTER.md) tightens the widest harmonic mean on faces 0 and 2 to 1.88130–1.88215. The same procedure on faces 15 and 16 gives 1.60978–1.61991, below the action bound from three transfers. The earlier intervals below use the short signals alone.

**The same short-record filter gives different answers at two nearby receivers.** At widths 32 and 64 the intervals are disjoint at each receiver. At width 16, the slope correction even makes observer 0’s result negative. The finite statistic is signed. It cannot be read directly as a positive proper area at every site.

The [24 electric returns](record.json) come from the [two balanced Level 202 launches](README.md) on the agreed aperture of the radius-3,000 and radius-7,904 cuts. This comparison reuses both records in full. It applies the [complete-sphere filters](../spectral_area/read.py) locally. The earlier positive difference of return probabilities is a separate statistic.

| Filter pair | 1597151106 on face 0 | Observer 0 on face 2 |
| --- | ---: | ---: |
| 16, 32 | 1.0382670821 to 1.0382670824 | −0.5142035994 to −0.5142035991 |
| 32, 64 | 0.3315469 to 0.3319473 | 1.6609158 to 1.6612039 |
| 64, 128 | 1.6140064 to 2.0249806 | 1.7426349 to 2.0723101 |

Units are squared light ticks per owner. These are deterministic bounds on every c2 completion preserving the measured aperture, for exact input. A difference between local readings does not determine their average over the full screen.

## Identical normalization

Let z = 1 − cos φ for a field phase φ per comparison. Its c2 range is [0,1/2]. For the unit local spectral measure at face i use the same functions as in the trace calculation,

    Fₘ(z) = 8π binom(m+4,4) z³ (1−z)ᵐ,
    Aᵢ(m,2m) = ∫ [(2m+5) F₂ₘ − (m+5) Fₘ] / (2 Aᵢ m).

Here Aᵢ without arguments denotes the c2 face weight. Both source faces have weight one. The combination keeps the constant term and cancels a term proportional to 4/(m+5). For a complete chart each face contributes 2Aᵢ owner equivalents. Weight the local values by those counts, sum and divide by the total count to recover the global statistic per owner. The test compares both implementations on individual phases and on a regular plane with exact longer return probabilities.

## Bounding unseen responses

The [electric inversion](read.py) gives the diagonal moments of degrees 0 through 24 in 1−z. Put x = 1−4z = cos θ. Use an equal mixture of signs for θ. The Chebyshev moments cⱼ of x are now the averages of uʲ for u = exp(iθ), with c₋ⱼ = cⱼ real. The Laurent expansion

    z³ (1−z)ᵐ = (2−u−u⁻¹)³ (6+u+u⁻¹)ᵐ / 8ᵐ⁺³

gives the polynomial coefficients exactly. Fold opposite powers and combine the two widths before bounding the remainder. Each unknown cⱼ has magnitude at most one. This first bound leaves a half-width of about 1.016 for the final pair.

The [replay](paired.py) tightens the bound using phase correlations. For a block of up to four successive omitted indices with maximum b from 25 through 48, write V = Σ aⱼ uʲ for its contribution with π removed. Project both 1 and V onto the span of uᵏ with b−24 ≤ k ≤ 24. The Gram matrix, both projections and both original norms depend only on differences of exponents of magnitude at most 24. For orthogonal projection Q, Cauchy–Schwarz gives

    |⟨1,V⟩ − ⟨Q1,QV⟩| ≤ ‖1−Q1‖ ‖V−QV‖.

Sum these errors, retain the simple absolute bound from index 49 onwards and intersect with the original interval. Singular blocks retain their simple bound. Arithmetic is rational with outward square roots and final rounding in units of π. The block size was chosen after comparing bounds on the same records. It affects interval width, and makes no assumption about unmeasured phases.

**Precision matters.** The [receipt](paired.json) includes the absolute gain of the last electric sum in the simple polynomial truncation. Since the leading coefficient of T₂₄(4R−3) is 2²³4²⁴, that gain at pair 64,128 is about 8.95 × 10¹². The projected intervals also use exact moments. The earlier millionth-precision certificate applies only to the other filter. These bounds leave physical resolution, the large-scale limit, proper-clock calibration and horizon identity open.

[One loop with five rounded readings](../action_area/FIVE.md) suffices for a one-sided upper bound on the middle pair even with an absolute error of 0.001.

From RER run

~~~sh
python3 -B -m model.candidate_laws.reciprocal_seam.openwave.row_28.light_area.paired
python3 -B -m pytest -q -p no:cacheprovider model/candidate_laws/reciprocal_seam/openwave/row_28/light_area/test_paired.py
~~~
