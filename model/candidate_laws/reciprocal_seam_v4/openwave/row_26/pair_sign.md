# Which way does an identified contact turn?

**A signed comparison on one visit distinguishes the registered turn from its inverse for every input.** It requires a shared phase reference. Both turns give the same transfer probability on a sharply labelled pair.

[Find the partners](pair_increment.md) · [Detector checks and six-holder calculation](test_pair_sign.py) · [Input preparations](one_visit.md)

## 2a · Two holders and one continuing record

Use 290 and 481 on the B layer of 288–291–290–481–483–480. Level 4, seed 2026120113, release `20261203-electric-seams-v1`, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. These are simulated follow-ups. Keep the original exterior and all three B contacts live. The three colours have equal charge. Assume an identified contact acting as exp(iθS) up to a common phase, where S exchanges the two colours. The registered turn has θ=π/4.

On fresh trials choose one of the [four common bases](one_visit.py) uniformly and one of the three unordered pairs of labels in that basis uniformly. Agree in advance on the order a<b. Both observers record the full colour label in that basis before the visit. Write A=1 if the two labels are ab or ba, and zero otherwise. Finish the visit without communication.

* On signed trials, 290 measures in the basis (a±b)/√2 and 481 in (a±i b)/√2, each with the third label left alone. Record the signs X,Y with zero for that third label. Score **−XY** for initial ab, **+XY** for ba and zero otherwise.
* On separate trials, read both colours in the original basis after the visit. Score one if A=1 and the labels have exchanged, zero otherwise.

Let a₀,z,w be the means of A, the signed score and the exchange score. All are per original attempt. Neither analyser depends on a distant answer. The initial measurements are invasive.

| Input before B | a₀ | z | w |
|---|---:|---:|---:|
| Dephased, outer or middle | 7/36 | 7/36 | 7/72 |
| Inner | 2/9 | 2/9 | 1/9 |
| Even inner, three or sharp marker at 288 | 1/6 | 1/6 | 1/12 |

The [test](test_pair_sign.py) projects the two actual labels, runs all three exchanges on the 729 words and retains every spectator outcome. Reversing the **Y analyser** reverses z without changing the contact. An unread record of the outgoing order before the sign test sets z to zero while preserving a₀ and w. Without a calibrated sense of the quarter turn the sign cannot be attributed to the interaction alone.

## 1 · Why arbitrary input correlations are allowed

After initial ab the pair is pure and independent of any spectators. The turn produces cos θ |ab⟩ + i sin θ |ba⟩. With the stated Y convention, XY sends ab to −i ba and ba to i ab, so the product mean is −sin(2θ). Initial ba reverses the sign. Therefore

    z = a₀ sin(2θ),       w = a₀ sin²θ,
    2θ = arg[(a₀−2w) + i z] modulo 2π.

The [four-basis identity](pair_increment.md#1--exact-bound-on-every-input) makes the initial probability of equal labels (1+⟨S⟩)/4. The random pair matches one third of unequal labels. Hence a₀=(3−⟨S⟩)/12 ≥ 1/6, and the odd probability on the **incoming** pair is 6a₀−1. This inference uses the preparations before the invasive questions. The sign result requires neither stationarity nor an uncorrelated initial pair.

Even the coordinate and Fourier bases alone give a₀ ≥ (1−1/√3)/6. Their two equal-label subspaces have orthonormal frames with cross matrix exp(4πi jk/3)/3, of norm 1/√3. The sum of their projections thus has norm 1+1/√3 by the block Gram matrix. The four-basis formula for the incoming odd probability need not hold with two bases. One common basis can give zero on identical sharp labels.

For the four-basis detector an absolute error ε on each mean costs at most √10 ε on the complex argument's input. If 6√10 ε<1, the angle error modulo π is at most asin(6√10 ε)/2. The signed mean alone separates the registered and inverse contacts for ε<1/6. These bounds assume the specified bases, repeatable input and contact family. A common phase and an additional whole turn in the odd channel remain invisible. The comparison determines no proper length, area or gravitational coupling.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_pair_sign" "$m.test_pair_increment"
~~~
