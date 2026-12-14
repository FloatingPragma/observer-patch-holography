# Three wave calibrations on the material used for the gravity test

**The same six observers can separate a change in the source from the phase of a weak test wave.** In the first three counts they can reconstruct three different settings for a [survey with two speeds and a third check](../row_26/speed_area.md). These readings calibrate a local dispersion relation. The existence of trajectories crossing a reconstructed ball is a further premise.

[Raw probabilities](dispersion_survey.json) · [Native replay](dispersion_survey.py) · [Independent comparisons](test_dispersion_survey.py) · [End control](test_survey_wall.py) · [Local current measurement](cell_current.md) · [One local sender](local_wave.md)

## 2a · Which observers read the wave?

Use the [same six holders](../row_26/six_radii.md) 288–291–290–481–483–480 in this order, numbered from zero. This is a prepared follow-up on Level 4, release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. Keep the same exterior, charge and priorities. Each holder counts continuing records including waits. A serves 12,34 and B serves 01,23,45. Use fresh copies for each stop and setting. Keep every miss.

The two comparison groups receive opposite small changes of the same preparation. Their equal mixture gives back that preparation exactly. On the one-marker words let Π denote their identity and write |j⟩ for a 2 at j among five 1s. For each of the dephased, outer, middle, inner and even inner arms take the marker preparation less Π/6 as D. Add a wave to the six-holder register by preparing

    I/729 + tD ± h (|ψ⟩⟨ψ| − Π/6),       t = 1/128,     h = 1/32768.

Here the register has three colours at each of six holders. The least eigenvalue is at least 1/729 − t/6 − 5h/6 > 0. Supply the mixtures, sign, phase reference and terminal comparisons. At count one, after A, the desired wave has the same normalized two-component ray in each of the three consecutive pairs, with amplitudes proportional to −exp(−ik), 1, −exp(ik). Take ψ to be its preimage under A. The release itself has no extra operation. This is an extended wave preparation across the guide. It does not represent emission by one local sender.

For a detector projecting on one normalized combination of the two marker placements in a pair, without restricting the other four holders, form

    F = (P₊ − P₋)/(2h) + 1/6.

The uniform reference contributes 1/9 to each P. The other background terms also cancel by linearity. The sign changes the same ray in every arm. Thus F reads the projected probability for the wave alone. The two P values must be retained to check changes in the material itself.

* **Space.** Put the marker on the first member of each pair. At count one let 288 and 290 compare the projectors onto (|0⟩ − z|2⟩)/√2 for z = 1, −1, i, −i, using supplied joint analyses. Then 3/2 times the two opposite-setting differences gives (cos k, sin k). Subtracting the opposite setting cancels a change in total weight. A mark of the marker position at release destroys both contrasts. With only one setting per quadrature and a presumed equal weight, that control would instead return two spurious values −1/4.
* **Time.** At count three let 290 and 481 project on the launch ray within their pair. Sum F over the rays (1,0), (1,1)/√2 and (1,i)/√2 to get S. Then cos²ω = (3S−1)/2. The positive half-trace convention selects 0 < ω < π/2. The overlaps alone leave the supplementary angle ambiguous and do not isolate either travelling branch. The central output has its full dependence region within these three cells over B then A.
* **Check the dispersion.** A separate sharp marker at 290 reaches 291 on the first visit with probability p = 1/2. Its signed wave pitch and the sharp transfer predict the time result. Both signs of all three pitches pass on every source arm.

To verify the last two steps, remove the common phase. On a cell the registered turn is αI+βX with α=(1−i)/2, β=iα, X exchanging the two positions. The next turn has the same diagonal and replaces X by the matrix with off-diagonals −exp(−ik), −exp(ik) in that order. The product has determinant −1. Multiply by i to give determinant one and half-trace (1+cos k)/2. The three projectors measure one positive axis on each of three orthogonal axes of a two-level system. For a determinant-one turn the sum of the three squared return overlaps is 1+2cos²ω. Each output here carries one third of the norm. This is the equal-price version of the [charged comparison](../row_30/README.md). Changing p by changing the law would require rechecking the removed phase and the branch.

## What the comparison calibrates

Use the repeated interior symbol implied by those turns. Write k for the positive envelope pitch relative to the alternating carrier. In cells and two-count sweeps its positive branch has

    cos ω = 1 − p(1 − cos k),        v = dω/dk = p sin k / sin ω,
    d = d log v / d log k = k(cot k − v cot ω).

| k | ω | v | d |
|---|---:|---:|---:|
| π/3 | .722734 | .654654 | −.172743 |
| 2π/3 | 1.318116 | .447214 | −1.451039 |
| π/2, reserved | 1.047198 | .577350 | −.523599 |

At absolute probability error 10⁻¹⁰ including rounding, the F error is at most 10⁻¹⁰/h. The calibrated pitch and half-angle errors are below .000014 and .000031 radians. With the interior identity exact the first error and the sharp probability error give an absolute d error below .0002. The [interval checks](test_dispersion_survey.py) use the sine Lipschitz bound and monotonicity of cotangent. These are requirements on probabilities. The unit-circle assertion in the replay checks exact calculated probabilities. For uncertain inputs use the error intervals on the two quadratures before testing consistency with a unit circle. No trial count or physical instrument with that resolution is claimed.

**The sign difference is deliberately blind to an additive source.** On the first positive pitch the raw central (1,1) hit changes by more than .0025 between inner and even inner. Reconstructing F removes the entire change. A marker imposed on matching copies therefore cannot by itself establish either gravitational refraction or its absence. Interactions that modify the preparation, the channel experienced by a localized signal or the receiver's own clock could give different readings.

**A measured change of the apparatus.** Substitute the [two held-end preparations E and D](../row_26/mechanical_wall.md), each less the dephased launch, for the source term. Apply a common random rotation to that term only. The [pair check](test_survey_wall.py) verifies an explicit 216-setting average on every matrix unit. Positivity still holds because each new preparation is positive and the rotated blank is bounded by I/6. On the live guide all raw pair readings agree. Omit only the 01 turn in B. At count three the E minus D differences in the three raw return probabilities are (−1,2,−1)/24576 at either sign. Both summation and sign subtraction lose this difference. The signed probe still sees the change of schedule. At π/2 the inferred cos²ω drops from 1/4 to 3/16. A change in the dispersion readout alone could reflect a changed apparatus.

## 2b · What still has to travel

The first two values of d differ by more than 1.27. This is enough to invert the proposed [two-speed comparison](../row_26/speed_area.md) if those waves propagate in an isotropic common geometry. The calculated v is a derivative of the interior dispersion. A short prepared wave on three cells supplies no packet flight at that speed, transverse direction, conversion to proper units or assurance that a single branch follows a ray. Those must be tested independently. The calculation does not assign an absolute energy to the branch.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_27
.venv/bin/python -B -m "$m.dispersion_survey"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_dispersion_survey" "$m.test_survey_wall"
~~~
