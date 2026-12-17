# Can two teams predict the motion of one colour?

**On a seven-holder Level 202 release, six local frequencies per team suffice.** B and D use one set of reports. A, C and E use another. Each predicts the later frequency of sightings at F and G. From one common mean position at write five, the launchers can vary the mean velocity over the next two writes along each of the three directions calibrated from the slow carrier band.

[Spacetime paper, N.14](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.pdf#page=133) · [Finite implications](OneColour.lean) · [Two teams' records](one_colour.json) · [Reader](one_colour.py) · [Independent path count](test_one_colour.py)

## 2a · What do the observers record?

Use [the same seven holders and contacts](MEETINGS.md#2a--which-readings-are-independent) as the two-sign experiment. The archive gives the registration. The release is a new prepared v4 comparison on `20261203-electric-seams-v1`, `level202-r3000`, seed 2026120202. The manifest SHA-256 is `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`.

Supply one colour 2 and six colours 1, with equal charges, the same cut readings and the same boundary at G. Keep the seven launch probabilities fixed across stops and withhold them from the readers. On each fresh copy the sender selects a definite launch site. No booking follows release. The repeating order is BC, CD with BF, DE with AB, DG. Every visit preserves the count of both letters. Exactly one terminal holder records colour 2. A sighting identifies the location of this mark at that stop.

Each holder counts its own continuing writes, waits included. Matching release records, the subsequent local counts and the copy labels is supplied. Observer 0's receipt numbers identify the apparatus only. Each receiver records whether it saw colour 2, including every miss. Bₙ is the frequency at B for count n. Use copies with no intervening readout of the colours.

### Two independent estimates

Use launch weights a,b,c,d,e,f,g in alphabetical order. The measured inputs for each team are six unconditioned frequencies. Both have the same calibration and trial protocol. They can use distinct copies with the same preparation distribution.

* B and D use B₁,D₁,B₂,B₃,D₃,B₅. Set d = D₁, a = 2B₃ − B₂, f = 2B₂ − B₁, c = 4B₅ − 2B₃ − d, b = 2B₁ − c, e = 2D₃ − (B₁ + d)/2.
* A, C and E use A₁,C₁,E₁,C₂,A₃,C₅. Set a = A₁, e = E₁, d = 2C₂ − C₁, b = 4C₅ − 2A₃ − d, c = 2C₁ − b, f = 4A₃ − 2a − C₁.
* In both cases g is the remaining weight. Normalization and the six rows are independent. The [Lean checks](OneColour.lean) prove uniqueness for each team on the respective frequency table.

The [terminal tables](meetings.json) supply the coefficients. Select rows and columns 64,32,16,8,4,2,1 in the seven-holder trial, counting from zero. All probability remains there. The [separate path calculation](test_one_colour.py) expands up to 4,096 alternatives per launch, sorts arrivals by the number of exchanges modulo four and adds the amplitudes before squaring. This reproduces the integer tables exactly. The [full exchange calculation](meetings.py) also includes the electric price and checks every launch word.

**Why five?** Without a launch report, launches at B and C give identical full distributions at stops 1 through 4. At five the respective chances of a sighting at B are 1/16 and 5/16. Absolute errors below 1/8 per estimate separate them. The roles reverse at C. Reading out the colours after each visit instead makes these arms indistinguishable for every positive count in the table. The result concerns records at terminal stops and the specified instrument.

## 2b · What is the position of a sighting?

Use the [separate signed comparisons](ENDS.md) calibrated by the [rank-three slow band](README.md#why-it-is-the-slow-band). On one end, A,C,E,F,G supply their port reports. On the other end B,D supply theirs. The two teams integrate the steps independently. In the following table one axial unit is b/√3, one transverse unit b, one normal unit H, with b² = (1+1/√5)/2 and H² = (1−2/√5)/3. Here b denotes the length calibration.

| End with origin C | A | B | C | D | E | F | G |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Axial | 0 | 1 | 0 | 1 | 0 | 3 | 3 |
| Transverse | −2 | −1 | 0 | 1 | 2 | −1 | 1 |
| Normal | 0 | 1 | 0 | 1 | 0 | 0 | 0 |

With the opposite outward axes and B as origin the other team obtains (1,−1,1) minus each column. Matched contacts and the B report fix this transformation before using the sighting frequencies. After conversion to a common length unit, both measure the three arms from B to A,C,F as unit steps with pairwise inner product −1/√5. The positive Gram determinant excludes every Euclidean plane for these six ranges. Every sighting is still on one of two planes at separation H. A plane with a binary label contributing to range fits all of these comparisons.

### Which motion can both predict?

Let Xₙ be the mean sighting position from fresh copies at n. Use V = (X₇ − X₅)/2 per matched local write. The second team obtains the shifted and reversed Xₙ and the reversed V. On the seven launch choices the map from launch weights to (1,X₅,V) has determinant −42,467,328 after scaling the rows by 1,16,16,8,128,128,128. [The inverse and tests](one_colour.json) show that the position and velocity together determine every sighting probability in the trial. This requires the specified mixture of definite launches. It gives no definite path between stops.

* **Vary motion at fixed mean position.** Begin with 43 launches per holder in the preparation weights. Add or subtract one row of `kinematics.perturbations_of_43_each`. All counts remain nonnegative and sum to 301, with X₅ = (8/7,0,2/7). The first pair of choices gives V = (±9/301,0,0), the next (0,±9/301,0) and the last (0,0,±9/1204). These integers specify mixture ratios. The frequencies are exact theoretical comparisons across repetitions. The number of laboratory trials needed to resolve them depends on the tolerances.
* **Hold even the full distribution fixed at five.** The equal choices B or C and D or F give the same entire sighting distribution at five. Their velocities are (3,19,9)/128 and (−9,−17,−3)/128. The histories distinguish them.
* **Leave out two receivers.** With weights (0,1,5,1,0,1,3)/11 B and D read (3,1,2,1,1,2)/11 and A, C and E read (0,3,0,2,1,1)/11, in the orders above. Both predict F₆ = 5/22 and G₈ = 9/88. Direct counts agree. X₅ = (16/11,0,4/11) and X₇ = (16/11,0,5/22). Between those endpoints the mean changes by −3H/22 along the normal only. Monitoring each visit gives F₇ = 7/44 in place of 5/22. The preparations were selected after inspecting the table. The held-out comparison tests the reconstruction on this law.

**Uncertainty.** For exact calibration and entry errors at most ε, either team infers each launch weight to within 9ε. A later sighting frequency has the same bound because the relevant column sums to one. If the six scaled-axis coordinates X₅,V are themselves measured to within ε per entry before the row multipliers, each recovered weight is within (2651/108)ε. Direct sightings at five and seven with errors bounded by ε per holder give error at most (8,8,2)ε in the three scaled mean coordinates and the same in V. Add calibration and clock errors separately if present.

**Scope.** A single marker avoids any matching of two moving ends. Half-separation gave a third variable in the [paired experiment](MEETINGS.md). Here the rank-three motion refers to averages of one-site sightings and the normal component measures occupancy of the other layer. The readings do not yet force a third extended direction, a conversion to proper lengths and durations or the identification of this marker with a freely propagating particle at large scales.

## Replay

Run the [archive and Collider checks](MEETINGS.md#evidence-and-scope) once for the shared inputs. The following commands use only this checkout from the research repository root.

```sh
m=model.candidate_laws.reciprocal_seam_v4.research.carrier_motion
.venv/bin/python -B -m "$m.one_colour"
.venv/bin/python -B -m pytest -q -W error -o consider_namespace_packages=true --pyargs "$m.test_one_colour"
(cd Lean && lake env lean ../model/candidate_laws/reciprocal_seam_v4/research/carrier_motion/OneColour.lean)
```
