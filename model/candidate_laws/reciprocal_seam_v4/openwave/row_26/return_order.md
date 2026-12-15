# How soon can the two-letter protocol resolve seven weights?

**Six visits suffice for one holder, five if the receiver and starting matching can change.** The minimum counts the longest delay on fresh copies with ordinary turns. Repetitions needed for precision are separate. [One controlled wait](return_action.md) changes the set of available questions.

[Exact rank check](test_return_order.py) · [Detector and calibrations](return_modes.py) · [31 ray settings](history_entropy.md#an-optional-local-averaging-instrument)

## 2a · What observers may compare

Use the Level 4 guide 288–291–290–481–483–480, numbered 0 through 5. Release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. Keep equal charges and the exterior fixed. Alternate B on 01,23,45 and A on 12,34. Count continuing records including waits. The starting visit is a supplied choice. Different starting choices must use copies of the same input.

Choose a common random ray from the 31 settings. Ask holder i for yes or no at launch, then holder j about the same ray k visits later. Use three times the unconditional probability of two yes answers. Keep every trial. The first question acts on the measured copy. The table includes normalization and, when different holders are allowed, simultaneous questions at k=0.

Assume the input averaged over common colour rotations is permutation invariant. The unknowns are the seven weights of permutation sectors for six holders and three colours. Permutation invariant means unchanged under relabelling the holders, and permits support in several sectors. If the input is already invariant under common rotations a fixed ray suffices. We do not infer permutation invariance from these comparisons.

## 1 · Cumulative ranks through delay k

| Allowed choices | 0 | 1 | 2 | 3 | 4 | 5 | 6 |
|---|---:|---:|---:|---:|---:|---:|---:|
| Same holder, A first | 1 | 2 | 3 | 4 | 5 | 5 | 6 |
| Same holder, B first or both starts allowed | 1 | 2 | 3 | 4 | 5 | 6 | 7 |
| Any ordered pair, one fixed start A or B | 2 | 2 | 3 | 4 | 5 | 6 | 7 |
| Any ordered pair, both starts allowed | 2 | 2 | 3 | 4 | 5 | 7 | 7 |

* Holder 290 alone can start B and use delays 1 through 6. Starting A instead, its delays 1,2,3,4,6,7 suffice. With one fixed ordered pair and one fixed start, only B with both sites in {290,481} reaches full rank by six visits.
* To finish by five, use 290 for both answers at delays 1 through 4 starting A. At delay five use 290 then 481 starting A and 290 twice starting B. All six questions are needed because normalization leaves six free weights.

A rank below seven leaves a nonzero change preserving normalization and all selected probabilities. Adding and subtracting a sufficiently small multiple from strictly positive sector weights gives two valid preparations. This excludes nonlinear decoding too, within the specified scalar readings. A larger outcome register or another intervention requires a new test.

## Independent calculation

For a diagonal trial with weights x,y,z, the six-fold tensor power gives homogeneous degree-six symmetric polynomials in those weights. Symmetric operators under permutation are spanned by tensor powers by polarization. Rotation averaging reduces the generating inputs to diagonal ones by unitary diagonalization. Thus the ranks of the readings are exactly their coefficient ranks on the seven monomials with exponent patterns 600,510,420,411,330,321,222. Normalization has coefficients from (x+y+z)⁶.

Propagate all six-letter words by the integer real and imaginary parts of I+i Swap. Divide probabilities by two for each contact. For initial input colour h and transition from a to b between the selected sites, the ray factor in the amplitude is vₐ conjugate(v_b), besides the initial selection. Averaging its square gives

    3 E[|v_h vₐ v_b|²] = (product of factorials of multiplicities in h,a,b) / 20.

In a cross term the phase exponents must balance. Distinct transitions can interfere only if both are diagonal. Their cross term uses the same factorial weight with a,b the two diagonal colours. The test sums both kinds, grouping input words directly by monomial. Each integer amplitude block has column norm squared at most 2¹⁷ on the schedules used. Even 729 words times 18 terms times 6 times 2¹⁷ fits in a signed 64-bit integer. All ranks use rational arithmetic.

For a normalized tensor input ρ^⊗6 (six independent copies), delay two at 290 from A gives 37/80 + 11 tr(ρ²)/80 − 3 tr(ρ³)/40. With the above coefficient order, the determinant including normalization is −4467824487/429496729600000 for the six-delay B test and 859340097/26843545600000 for the five-delay mixed test. Nonzero determinants establish identifiability. They supply no precision guarantee or conversion to proper time.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_return_order"
~~~
