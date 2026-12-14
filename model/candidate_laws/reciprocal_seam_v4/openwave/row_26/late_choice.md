# Can a later detector setting measure an earlier area?

**The reference colour changes the proposed area reading by more than the entire effect we want to measure.** The first trial radius already decides this. A detector whose cost is supposed to equal the earlier area response in every setting fails. A particular detector could still have the right calibration. That requires independent evidence about the boundary.

[Letter delivery](letter_cost.md) · [First-radius check](test_late_choice.py) · [Finite error proof](LateChoice.lean) · [Proper survey](angular_area.md)

## 2a · Keep the early record fixed

Use the same Level 4 [six-holder preparation](six_radii.md) and settings as the [delivery test](letter_cost.md), release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. These are calculated follow-ups. The proper survey below is a proposed comparison.

1. For each preparation parameter t, retain the original short record, or use an equivalent copy for the survey if the instruments interfere. Include all skips. Close the earlier record before picking a delivery setting. An earlier area estimate must have the same distribution for every independent later choice. Do not condition on recovery.
2. After the first letter x is known, choose the successor of x, an independent uniform letter or x itself as the common reference. Keep the second letter y private at its holder. After three continuing visits the other five holders compare their colour records. Every choice recovers y. Measure the mean reader score Qᵣ by the ordered comparisons on matched copies.
3. Compare slopes about the uniform preparation. Write c for the derivative of the short entropy in nats, a for the derivative of proper area at fixed proper volume and η for the common conversion from area to nats. The trial area estimate is (ln 2/3) Qᵣ′ in the same units as ηa. Additive constants have no effect.

The first radius uses 18 direct and 36 analysed settings per central holder out of 2,400. The [exact calculation](test_late_choice.py) starts with the six possible launches and checks the recorded slopes against their coherences. The three estimates are −c, 0 and 2c. All table entries are divided by ln 2.

| Preparation | c / ln 2 | Successor | Uniform | Same | Smallest possible worst error |
|---|---:|---:|---:|---:|---:|
| Inner | 1/1600 | −1/1600 | 0 | 1/800 | 3/3200 |
| Middle | 1/3200 | −1/3200 | 0 | 1/1600 | 3/6400 |
| Even inner | −1/1600 | 1/1600 | 0 | −1/800 | 3/3200 |

The extreme estimates differ by 3|c|. The sum of their absolute errors relative to any one earlier ηa is at least that large. Their midpoint c/2 attains the minimum worst error 3|c|/2. Exact stationarity would give ηa = −c and hence an error 3|c| on the same-letter arm. The [scalar proof](LateChoice.lean) takes c positive. Negating all readings gives the negative case. For uncertain estimates, reduce the separation by both endpoint error bounds before halving. This obstruction concerns one common calibration of the raw detector scores. It leaves room for a physically selected detector or independently justified corrections.

## Does the cheapest reader select the scale?

All choices have mean score 2 per used setting at the reference. With a fixed lottery of probability u for the same letter and the remainder split between the two other letters, the [orientation average](LetterScore.lean) gives, on the affine launch,

    Qᵣ(t) = 2w + (9u−3) t c / ln 2,

where w is the fraction of used settings. When tc is positive, every u=0 choice minimizes this cost. When tc is negative, u=1 minimizes it. The minimum has a corner at zero for c nonzero. Minimizing the worst cost over three sharp letters instead selects a uniform lottery. Indeed the worst score is three times one minus the smallest blank probability. This criterion erases the derivative. Both calculations concern the reader score alone and omit apparatus work.

Requiring zero reader score when the short answer already fixes y forces the successor in this class. Establishing this requirement physically and identifying the resulting cost with proper area are independent tasks.

## 2b · A geometric comparison with a sign and a scale

Use the [radial and transverse survey](angular_area.md) on the original material. Match volumes, compare complete sweep averages and predict the first-radius area slopes **before** using any geometry data. For a positive η the inner and middle slopes must both be negative, in ratio two. The even inner slope reverses the inner one. If an independent binary boundary surplus area a₂ establishes η=ln(2)/a₂, the three predicted slopes are −a₂/1600, −a₂/3200 and +a₂/1600. Those are per unit mixture parameter. Message counts on the [binary guide](../row_28/relay_capacity.md) and the three-colour reader cannot set a₂.

This comparison tests a necessary consequence on one proposed rest slice. The [regional theorem](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L1160-L1179) also requires calibrated matter stress, the area to curvature estimate and stationarity on matched regions in ten directions with bounded errors. This experiment supplies the entropy derivatives and an exclusion of one detector interpretation. It does not measure a proper area, G, a force or a rest energy.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_late_choice"
(cd Lean && lake env lean -DwarningAsError=true ../model/candidate_laws/reciprocal_seam_v4/openwave/row_26/LateChoice.lean)
~~~
