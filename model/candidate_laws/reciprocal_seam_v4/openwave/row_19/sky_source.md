# Can one sky power measure the source inside an orbit?

**Two preparations give exactly the same binary answer distribution at the same range and the same total energy. The energy inside differs by a factor of two.** A second range separates them. This tests an additive extension of the [marked sky comparison](../row_26/sky_clock.md) under a supplied placement rule.

[Probabilities](sky_source.json) · [Calculation](sky_source.py) · [Independent checks](test_sky_source.py)

## 2a · A blind draw and a held reading

Use four independent copies of the [signed pulse](../row_26/six_marks.md). Select one uniformly before each trial. In that copy the two guide pairs share a random sign, with fresh independent tap choices. Each tap counts two continuing writes per sweep from its release. Supply the same calibration m = 1/8 + sweep/960 on each copy, width 1/80 and comparison epoch 1/2. The origins belong to the separate preparations. Keep every comparison. These are simulated expectations.

For setting d use the marked draw, weighting each nearest-sweep direction bin by 2m times its uniform probability. With measured blank rate c and agreement p(d), the single-copy power is N²(2p(d)−1)/c². It equals E/d for E = π Σ m h²/N from the full tap series, where h is the centred primitive difference. Indeed every bin carrying signal has uniform weight 1/(Nd). All settings are aligned, d ranges from 1/16 to 11/16, and stops 30 through 690 fit the 770-sweep guide. Even shifting the launch six sweeps later keeps its entire response strictly inside the shortest menu. This changes E by a factor 81/80. The unweighted draw would miss that change.

Assign each copy a radius R. At survey radius w, set d=w for R=0. For the exterior copies draw d=R−w or R+w with respective probabilities d/(2R). Ignore the placement and setting flags in the tested scalar. Multiply the power inferred from pooled agreement by four to obtain P(w).

| Four R labels | Agreement at u=1/8 | Held agreement at v=3/16 | P(u)/E | P(v)/E |
|---|---:|---:|---:|---:|
| A · 0, 0, 1/2, 1/2 | .500028585488 | .500020962691 | 20 | 44/3 |
| B · 0, 1/4, 1/4, 1/4 | .500028585488 | .500024774090 | 20 | 52/3 |

Here E=13.812193. With exact settings the held gap exceeds .0000038, so absolute errors below .0000019 per rate separate the predictions. This does not assert achieved shot precision.

## 2b · Which geometrical inference survives?

Grant Euclidean delay coordinates and additive independent powers, each obtained in its **own source-centred** comparison. On a uniform sphere of translates at radius R the distance d satisfies d²=w²+R²−2wR cos θ. Its density is d/(2wR) on [|R−w|,R+w]. Hence the angular mean of E/d is E/max(w,R). The positive two-node draw integrates this particular kernel exactly for exterior shells. The other powers and all sampling probabilities are fixed before the trial. This is a test of the supplied delay menus. It establishes neither the actual placement of a galaxy nor a single receiver with one common clock performing all translations. Coherently superposing fields before squaring can introduce cross terms.

On any empty band where the kernel holds with full support, P(w)=E_inside/w+constant. Thus

    E_inside = [P(u)−P(v)]/(1/u−1/v).

The two estimates are 27.624387 and 13.812193. With c>.87 fixed, absolute errors of 10⁻⁷ per pooled agreement cost less than .731 in each estimate. A common error in c cancels in their ratio. A copy-dependent normalization requires calibrating the copies before adding powers.

Even granting that these energies count as ordinary mass in common units, a function only of P(u), u and total energy cannot predict a nonzero excess proportional to √E_inside/u for both preparations. The required ratio is √2, giving a worst relative error of at least (√2−1)/(√2+1). This tests the **enclosed-mass extension** of the [compact quadrature hypothesis](../../../reciprocal_seam/openwave/row_19/GRAVITY_CHAIN.md#why-an-outer-star-can-keep-its-speed), without asserting that hypothesis inside matter. Outside all sources one radius suffices for total energy. Differentiating the additive power there produces an inverse-square term. A square-root response, its absolute scale, an additional active stress and its effects on motion and light still require independent evidence. The prepared pulse disperses.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_19
.venv/bin/python -B -W error -m "$m.sky_source"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_sky_source"
~~~
