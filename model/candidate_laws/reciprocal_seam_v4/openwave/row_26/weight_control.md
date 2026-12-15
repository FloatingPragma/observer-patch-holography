# Same eight regions and volume, different conserved scores

**The two launches agree on every measurement confined to any one face at launch. Their conserved exchange scores are 158/17 and 154/17.** Even at the next stop all eight regional spectra still agree between them. One shifted triple supplies the missing information if the full face readings are available. A separate recurrence condition also removes the ambiguity.

[Exact readings](weight_control.json) · [Construction](weight_control.py) · [Checks](test_weight_control.py) · [Independent native history](half_exposure.md) · [Volume convention](dual_face.md)

## 2a · What the same observers can distinguish

Use the [Level 4 guide](six_radii.md) of release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. Holders 288, 291, 290, 481, 483, 480 are 0…5. Keep the same charges, fixed exterior and parked lowers. A serves 12 and 34, B serves 01,23,45. Launch before A. Count continuing local records including waits. Use matched fresh copies for incompatible readings and no earlier probes. This is a simulated follow-up with supplied preparation and alignment.

Take the four faces 012,013,024,034 and their complements. Each picks one holder from each mirror pair. Let d_f be the probability of the antisymmetric colour determinant on face f. Compare full triple readings across copies, without pairing a record on one face to an outside record from the same trial. Separately obtain the common-basis six-name histogram and the difference Gram matrix G of the [direct and dual comparison](dual_face.md).

For the discriminating test on 123, holders 291, 290 and 481 use the supplied [forward routing](ordered_sign.md) at launch. Swap 12, make one native turn on 23, swap 12 again and compare the two names on 12. Retain every result. Independently measure the conserved Q from [native repeats](half_exposure.md) starting at the next B with no earlier probe.

| Launch dial t | All eight initial d_f | Routed equality | Q | d₀₁₂ one sweep later |
|---|---:|---:|---:|---:|
| −1/17 | 1/17 | 9/68 | 158/17 | 4/51 |
| 0 | 1/17 | 5/34 | 156/17 | 1/17 |
| +1/17 | 1/17 | 11/68 | 154/17 | 2/51 |

Absolute error below 1/68 per routed probability separates the extreme arms. With no routing the later d₀₁₂ separates them at error below 1/51 per arm. These are probability tolerances. A single later determinant need not recover Q on other preparations.

## 1 · A phase between determinant products

Write u_f for the normalized [determinant product](mirror_sector.md) on f and its complement, each ordered by increasing site. On the five-dimensional singlet space define

    x = u₀₁₂
    y = (−u₀₁₂+u₀₁₃+u₀₂₄+u₀₃₄)/2
    X = i (|x⟩⟨y| − |y⟩⟨x|)
    ρ(t) = (I+12Z)/17 + tX.

The four product vectors have pairwise overlap 1/3. Thus x and y are orthonormal, both perpendicular to the balanced mirror line Z. The two vectors (x∓iy)/√2 receive probabilities 1/17±t. Supply the other two orthogonal directions perpendicular to Z with weight 1/17 each and the mirror line with weight 13/17. Leave the preparation label unread. This proves positivity for |t|≤1/17.

The exact test traces out the complementary word in all 90 admissible colour words. It gives zero for the reduction of X on every one of the eight triples. Each triple therefore retains its entire reference operator, the uniform distribution on the same 17-dimensional support. This holds for every detector on any one such triple including access to phase. Its logical entropy, full entropy and complete spectrum are unchanged. The six-name probabilities in a common basis also stay fixed since X is purely imaginary in the word basis and the preparation is a singlet. Hence G=(8/17)I, both proposed volumes and every labelled area stay fixed.

After A the perturbation AXA† remains purely imaginary. The two extreme arms are complex conjugates, including on each triple, giving equal spectra and all the same common-basis name frequencies. Some regional operators now differ. After BA the first determinant changes with slope −1/3. The launches are not sweep steady.

## How much extra information is required?

Full single-face readings on each of the eight triples can give all nonmirror odd rates pᵢⱼ and all their triple commutators. Write S for swap, P=(I−S)/2 and

    Dᵢⱼₖ = i[Sᵢⱼ,Sⱼₖ].

An ordered test as above gives ⟨D₁₂₃⟩=4p_routed−2(p₁₂+p₂₃), with p_routed=1−2 Pr(routed equality). The relabelled test applies to any face with the corresponding supplied routing. On a singlet the five odds incident at any holder sum to 3, as checked on the entire operator basis. Thus its missing mirror rate follows. Define C as the sum of all three odd projectors on a specified triple. For arbitrary singlet launches **one extra directed comparison**, D₁₂₃, suffices in addition to these face measurements.

    Qreal = 2(P₀₁+P₄₅) + C₀₁₂+C₁₂₃+C₂₃₄+C₃₄₅
    Q = Qreal + D₁₂₃ + (−D₀₂₄+D₁₂₅−D₂₄₅+D₃₄₅)/2.

Indeed the four ordered interior corrections sum to (−D₀₁₂+D₁₂₃−D₂₃₄+D₃₄₅)/2 by expansion of the A turns. D is alternating in its indices. Its sum over the free index at fixed other two vanishes on singlets by the incident swap sum. Summing Dᵤᵥ₂ over u in 05 and v in 14 therefore gives −D₁₂₃−D₂₃₄. This gives the displayed formula. The test checks it independently against the native action derivative. On these launches ⟨D₁₂₃⟩=−2t. The example proves that zero extra comparisons cannot work on this domain. No such sufficiency claim uses only the entropies.

## What changes with sweep steadiness?

On every singlet the full physical triple spectrum has the entries d_f once, two octet weights each repeated eight times and ten zeros. The [representation argument](three_balance.md) allows the two octet copies to mix. Sort the 27 eigenvalues. Their alternating sum starting with plus is d_f because every other block has even length. This works through degeneracies and costs at most the sum of the absolute eigenvalue errors.

When the preparation repeats under BA, four such **labelled spectra** therefore determine Q by the [one-stop identity](face_score.md). Errors ε in each recovered d_f cost at most 182ε/8 in Q. Entropy alone need not retain these eigenvalues. Assuming sweep recurrence on the basis of two matching common-basis histograms would miss the present control.

## 2b · Mass interpretation

The ambiguity is about a dimensionless conserved action score on this guide. No one-stop rule based solely on the four regional spectra and either comparison volume can return that score on all admitted singlets. This places a condition on attempts to use catalogue entropy as an energy meter. Neither Q nor the Gram determinant has been independently calibrated here as rest energy or proper volume. The control does not exclude mass inference using other records or stronger dynamical premises.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -W error -m "$m.weight_control"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_weight_control"
~~~
