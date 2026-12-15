# A shared colour record with a separately measurable cost

**Observers 291 and 481 each write a uniformly random trit.** Comparing their answers reveals either a sum or a difference. Changing which joint question they ask leaves the entire initial colour table of every neighbouring pair unchanged, yet the conserved guide score rises by **11/146**. After one free visit observers 290 and 481 distinguish the two preparations. A control preserves every pointer frequency while reversing the score difference.

[Recorded probabilities](shared_pointer.json) · [Calculation](shared_pointer.py) · [Checks](test_shared_pointer.py) · [Regional calibration](../row_26/joint_regions.md) · [Earlier sharp record](letter_mark.md)

## 2a · Make a shared record

On 288–291–290–481–483–480, indexed 0–5, use the [prepared reference](../row_26/joint_regions.md) with q=1/2. Level 4, seed 2026120113, release `20261203-electric-seams-v1`, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. These are calculated follow-ups on the same tree with fixed exterior and equal charges. Count continuing records including waits, beginning before A on 12,34 then B on 01,23,45. Supply the preparation, coherent colour controls and a pair of three-valued pointers in a separate apparatus slot.

For any selected holders i,j prepare the two pointers in the equal coherent sum of |t,−t⟩ over t=0,1,2. Use one common colour basis with labels 0,1,2 in this paragraph. Each party acts only on its own pointer and colour. Add the first colour x to the first pointer. Add either y or −y to the second. The holders write both pointer answers r,s, modulo three, and later compare r+s. Keep every result. Neither local answer alone conveys any colour. The two protocols have the same local dephasing channel.

On fresh copies use separate terminal comparisons. Read each neighbouring pair in a common random choice of four colour bases immediately, after A and after ABA. Count matches and apply the [three-stop formula](../row_26/one_visit.md#the-score-without-stationarity) for the conserved ordered score Q. Other copies resolve the three sectors of each triple. An entropy derivative refers to increasing the probability of a pointer intervention from zero at the undisturbed reference. The difference of these two slopes is a linear response. The score differences below are exact for full interventions.

## What the observers compare

Let Δ mean difference protocol minus sum protocol. On the 291,481 comparison the predictions are

| Event | Sum | Difference |
|---|---:|---:|
| r+s=0 | 1/3 | 28/73 |
| Colour match on 290,481 at release | .345890411 | .345890411 |
| Colour match on 290,481 after A | .363356164 | .356678082 |
| Conserved score Q from the three stops | 4.479452055 | 4.554794521 |

The one-visit contrast has magnitude .006678082. An absolute error below .0033 per match rate keeps its sign. For the total, the three-stop formula has sum of absolute coefficients 16 in odd probabilities, each inferred as one minus twice the match rate. Thus ε per match costs at most 64ε for ΔQ. The sign is separated at ε=.001. These are precision requirements, with no assertion of achieved sample precision.

The same experiment on all 15 pairs has a short prediction. Count the contiguous triples containing **both** participants, and add two if the pair itself is the left or right end link. Call this number w. Then

    ΔQ = w (11/146) = (3w/2) ΔPr(r+s=0).

| Selected pair type | Number | w | ΔQ |
|---|---:|---:|---:|
| End neighbours | 2 | 3 | .226027397 |
| Other neighbours | 3 | 2 | .150684932 |
| One intervening holder | 4 | 1 | .075342466 |
| Farther apart | 6 | 0 | 0 |

The formula uses the specified coherent pointers. The guide distances here only label which comparisons share a triple. The count w is not an inverse-square profile.

## Why the overlap is visible

For the selected pair the prepared odd probability is p=17/73 and the equal-colour probability in one common basis is (1−p)/2. The sum flag is uniform by simultaneous colour relabelling. The difference flag vanishes exactly on equal colours. Discarding the two meter labels after writing multiplies each material matrix entry by the indicator of the same flag on both sides. Indeed each pair of written answers has a unique contributing t for each colour word and amplitude 1/√3. Pooling preserves all coherences within the same flag.

Tracing out either participant leaves the same unconditioned marginal in both protocols on **all remaining holders**. Consequently every pair except the selected one agrees. On the selected pair, swapping x,y preserves the sum. It preserves the difference only if x=y. The swap expectation changes from 1−2p to (1−p)/2, raising the odd mean by (1−3p)/4 = 11/146.

Both pooled preparations are real in this basis. At either initial order the imaginary commutator in the [ordered energy](../row_26/pair_extension.md) has zero expectation. The interior q reading therefore equals the sum of the three pair means, and each end reads twice its only pair. This proves the w formula. Each participating triple has an entropy slope difference (2 ln 2/3)·11/146 by the [calibrated regional identity](../row_26/joint_regions.md). For 291 and 481 the only affected triple is centred at 290. Both neighbouring active prices agree, but the [independent relay action](../row_26/strain_overlap.md) at 290 changes by 11/146 in its comparison units. The immediate free-layer price contrast is zero. These are different work comparisons.

The replay propagates the six-colour register through the native turns and records the local frequencies, with probabilities and scores rounded to the nearest 10⁻⁹. The independent check applies explicit controlled additions on four trits, reconstructs the one-visit reading from the four affected stations, and compares all delayed estimates with the incidence formula.

## Two controls with the same pointer answers

* Use a classical mixture of |t,−t⟩. The same pointer histograms result. Both questions remove all unequal local alternatives, giving zero score contrast.
* Retain maximal entanglement but multiply each amplitude by exp(±2πit/3). Randomize the sign equally and leave it out of the comparison. The local and joint pointer frequencies remain unchanged. On the sum arm the exchange coherence at unequal colours is multiplied by cos(2π/3)=−1/2. On the difference arm it is still lost. The score contrast is now **−w·11/292**. The independent local calculation checks both signs on 291–290–481 and retains all answers.

**2b · Why a gravitational inference is still open.** The pointer comparison identifies an overlap contribution to a conserved material score on this apparatus. The report table alone does not determine its sign. The original quantum operation and a second material comparison matter. The calculation supplies no autonomous recording rate, independently priced meter, proper volume or mass conversion. Inferring excess gravity requires that the observed change enter the same calibrated stress as ordinary matter, with the strength and spatial distribution determined by the process. No galaxy profile or particle identification follows.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_19
.venv/bin/python -B -m "$m.shared_pointer"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_shared_pointer"
~~~
