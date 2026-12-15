# Can seven observers predict motion from one set of comparisons?

**Yes, for one marked colour on this Level 202 guide.** At count five each holder answers one fixed yes-or-no question on each fresh copy. Six pair correlations and the seven individual means predict every sighting probability at six and seven. They also give the three components of the change in mean position. Arbitrary coherent preparations and mixtures are allowed within the one-mark sector. Even every single sighting frequency through five together with all pair exchange prices at five can leave all three components undetermined.

[Measurements](seven_flow.json) · [Calculation](seven_flow.py) · [Lean identities](SevenFlow.lean) · [Exact checks](test_seven_flow.py) · [Replay and accuracy](test_seven_launch.py) · [Simpler test for definite launches](seven_price.md) · [How long one setting works](seven_sweep.md)

## 2a · Identify the holders before predicting anything

Use the seven-holder apparatus from the parallel carrier-motion investigation. The [extracted records](seven_registration.json) identify the guide in release `20261203-electric-seams-v1`, run `level202-r3000`, seed 2026120202, manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. The [extractor](seven_registration.py) verified the manifest, journal, reciprocal offers, priorities and settled loads against the release. The [local check](test_seven_registration.py) uses the committed journal and both pilot frames. This selection was made after inspecting the registration. The archive does not contain the following colour experiment.

| Holder | Offset | First receipt at observer 0 | Local angle in π/4 | Position in chart units |
|---|---:|---:|---:|---|
| A | 1549354427 | 2098 | 0 | (0,−2,0) |
| B | 1549354425 | 2097 | 3 | (1,−1,1) |
| C | 1549354378 | 2096 | 0 | (0,0,0) |
| D | 1549354381 | 2095 | 2 | (1,1,1) |
| E | 1549354383 | 2096 | 3 | (0,2,0) |
| F | 1549354430 | 2098 | 1 | (3,−1,0) |
| G | 1549354373 | 2094 | 2 | (3,1,0) |

Observer 0 has offset 1597151118. Its receipt numbers identify the reports. The experiment uses each holder's continuing writes from the matched release, including waits. Supply one colour 2, six colours 1, equal charges and a fixed exterior at G. The live internal priorities 4,5,6,10,15,26 put the contacts in the repeating order BC, then CD with BF, then DE with AB, then DG. The [registered update](../../SPEC.md#the-local-comparison) conserves the mark. The fixed electric term contributes a common phase.

One team uses the listed chart. The other takes B as origin and reverses the axes. For site x the second reports x_B−x. Convert the three chart components to a common unit by multiplying respectively by b/√3, b, h where

    b² = (1+1/√5)/2,        h² = (1−2/√5)/3.

The [signed port readings](slab.md) fix the Gram matrix of the three arms at B. Align the other port triple by reflection before combining directions. The test reconstructs both triples from the registered port service and checks every oriented internal link. The three unit steps have pairwise product −1/√5. This gives three independent directions in the calibrated chart. Sightings still occupy two layers. The construction supplies alignment and length units.

## 2a · What each observer records

Use the same angle φᵢ from the table on every launch. At count five, each holder records a sign, the outcome ±1 of

    Oᵢ = (Z + √3 (cos φᵢ X + sin φᵢ Y))/2.

Here X,Y,Z are Pauli matrices on colours (1,2), with Z=+1 for the unmarked colour and Y|1⟩=i|2⟩. This requires a common phase convention and calibrated local mixing. Pool all outcomes by trial identity. Let μᵢ denote the mean sign and τᵢⱼ the mean product **on the same copy**. Use

    nᵢ = 1/2 − μᵢ
    Cᵢⱼ = (2/3)(τᵢⱼ + 1/4 − (μᵢ+μⱼ)/2).

The nᵢ predict the probabilities of finding the mark at five. The following quantities predict probability transferred **toward the second holder** of each contact.

    u = J_CD = (n_C−n_D)/2 + C_CD
    v = J_BF = (n_B−n_F)/2 − C_BF
    w = J_AB = (n_A−n_B+v)/2 + (C_AB+C_AF)/√2
    t = J_DE = (n_D+u−n_E)/2 + (C_DE+C_CE)/√2.

At six subtract u from C and add it to D, subtract v from B and add it to F. At seven make the corresponding changes w from A to B and t from D to E. Compare with fresh copies stopped at those counts with **no prior measurement**. Write Xₖ for the mean chart position at the indicated local count. In the first chart

    V = (X₇−X₅)/2 = (w+u+2v−t, w+u+t, w+u−v−t)/2.

The second chart gives −V. Both teams agree on the displacement after converting their axes. V is the change in mean position over trials, in chart units per continuing record. It assigns no path to a single mark between reports and no inertial velocity to the apparatus.

## 1 · Derivation from the action

For derivation only, let aᵢ be the amplitude for the mark at i. Write zᵢⱼ=conjugate(aᵢ)aⱼ, extended by averaging for mixtures. Restricting the sign effects to one mark removes terms that change the count. It gives nᵢ=|aᵢ|² and Cᵢⱼ=Re(exp(−i(φⱼ−φᵢ)) zᵢⱼ). At a live contact the exchange is (I+iS)/(1+i). The transfer equals (nᵢ−nⱼ)/2+Im zᵢⱼ. Substituting the two first outputs into the next two contacts gives the four expressions above. The Lean file checks these identities and the change of mean position. The tests compare every matrix entry on the seven-dimensional sector and independently project all 128 sign words.

**Which action response carries the direction?** In a comparison instrument let S(λ) send i to j with phase exp(iλ) and the reverse with the conjugate. Define p(λ) as the mean of (I−S(λ))/2 immediately before that turn. Then p(λ)=(nᵢ+nⱼ)/2−Re(exp(−iλ)zᵢⱼ). With the nominal gate fixed,

    Jᵢⱼ = (nᵢ−nⱼ)/2 − p′(0),
    p′(0) = [p(π/2)−p(−π/2)]/2.

The exchange part of the source generator is 2g times this projector, with g=π/4. The local sign protocol recovers the relevant derivative without introducing a phase into the free law. The untwisted mean p(0) can miss its sign. This is a marker current. Its identification with gravitational stress or energy transport would require a separate implication.

## Controls and resolution

* **Definite launch mixtures.** Equal choices B or C and D or F give exactly the same sighting probabilities at five. The velocities are (3,19,9)/128 and (−9,−17,−3)/128. The [six-reading test](seven_price.md) suffices under that preparation assumption.
* **Missing orientation.** At five, prepare the normalized B±iF superposition with probability 2/7 and each remaining site alone with probability 1/7. These prescriptions can be pulled back through the known turns to prepare at launch. The single sightings are uniform and every odd probability is 1/7. V is ±(5,1,−1)/28. Reversing all detector angles without changing the decoder reverses that answer.
* **Even earlier sightings can agree.** At five let K=i(|D⟩⟨E|−|E⟩⟨D|+|E⟩⟨G|−|G⟩⟨E|). The two prepared mixtures (2I±K)/14 are positive since the extreme eigenvalues of K are ±√2. Every holder has probability 1/7 at each stop from zero through six on both arms. At five all 21 pair odd rates also agree. At seven D and E shift oppositely by 1/28 and V=±(1,−1,1)/56 in chart units per continuing record. A six-frequency sighting calibration that assumes definite launches would assign zero. Among imaginary variations at five leaving those odd rates fixed, the single-site histories through five have rank seven. Adding V gives rank ten. Thus all three velocity coordinates can vary locally at fixed earlier readings.
* **Accuracy.** With absolute error ε on each sign mean and each same-trial product mean, the component errors on V are at most (3.943,3.277,2.777)ε. The seventh-count sighting costs at most 3.553ε per holder. The alternate tilt (Z+cos φ X+sin φ Y)/√2 works with a largest velocity gain below 5.713. These are deterministic bounds with exact settings. No sample count, measured laboratory precision or Planck time is assumed.

The receipt stores ordinary launch columns, both mixtures and coherent controls. Probabilities are rounded in units of 10⁻¹². Sign words are in lexicographic order with − first. Pair means follow CD,BF,AB,AF,DE,CE. The current order is CD,BF,AB,DE.

## 2b · Which gravity question can this test?

The control with identical histories through six changes the probability current while preserving the earlier sighting record. It offers a way to test a proposed velocity-dependent source on the shared chart. A separate clock, range or angle comparison needs to respond to that same source with the predicted strength. The kinematics here supplies neither a shrinking volume nor an inverse-square force.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$p.seven_flow"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_seven_registration" "$p.test_seven_launch" "$p.test_seven_flow" "$p.test_seven_price"
cd Lean
lake env lean -DwarningAsError=true ../model/candidate_laws/reciprocal_seam_v4/openwave/row_26/SevenFlow.lean
~~~

To repeat extraction with the full data mounted, run the module `seven_registration` with the path of the `level202-r3000` directory as its argument. Ordinary tests need only the committed files.
