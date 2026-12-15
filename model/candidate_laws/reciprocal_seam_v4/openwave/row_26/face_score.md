# Can the faces predict the conserved score?

**One set of four labelled face readings determines the conserved score on a sweep-steady preparation. Five successive sets suffice on any colour singlet of the same guide.** The labels matter. Two changes can have the same unordered area slopes and opposite score slopes. This calibration gives the dimensionless exchange score. It does not measure gravitational mass.

[Exact certificate and controls](face_score.json) · [Calculation](face_score.py) · [Independent tests](test_face_score.py) · [Fixed determinant](steady_dual.md)

## 2a · What to measure and what to hold out

Use the [Level 4 path](six_radii.md), release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. Observers 288, 291, 290, 481, 483, 480 occupy sites 0 through 5 with the same exterior and parked lowers. A serves 12 and 34, B serves 01, 23 and 45. These are simulated follow-ups with supplied six-colour singlet preparation and basis alignment. Use matched fresh copies, unprobed until the terminal setting.

Before A all six report names in one common basis. Retain the four determinant probabilities in this order,

    d = (d₀₁₂, d₀₁₃, d₀₂₄, d₀₃₄),       d_f = 1 − (4/3) Σ eᵢⱼ,

where the sum uses the three within-face probabilities of equal names. The test checks the compressed word statistic against the [determinant projector](three_balance.md) on the entire singlet space. In the proposed [dual chart](dual_face.md) these data can also be read as d_f=1−(8/3) det(G) A_f² if the Gram determinant and each labelled triangle area are known. The two calculations from names are not independent surveys.

Hold out the [live price comparison](price_profile.md). On fresh copies let pᵢⱼ(k)=1−2 eᵢⱼ(k) at the stop after k continuing records including waits. With l(k)=p₀₁(k)+p₄₅(k) and m(k)=p₁₂(k)+p₃₄(k), the [conserved sum](pair_extension.md) at launch is

    Q = 2l(0) + m(0) + l(1) + 2p₂₃(1) + m(2) + 2l(3).

Here the initial end terms use the two adjacent pairs even though the ends wait at A. The tests verify this formula against the sum of all six ordered operators, including end contributions. No price reading enters the measured face vector.

## One stop when the preparation repeats after BA

Let o, m₁ and i be the odd means on 01, 12, 23. On the five Hermitian [sweep modes](held_pressure.md), changing coordinates from normalization, o, m₁, i and d₀₁₂ to normalization and d has determinant −128/105. Eliminating the rates from Q=10o+4m₁+2i gives

    8(Q−9) = 59 d₀₁₂ + 44 d₀₁₃ − 58 d₀₂₄ − 21 d₀₃₄.

The coefficients follow from the turn operators before testing the launches. At the [balanced reference](mirror_sector.md), det G=g³ with g=8/17. At fixed determinant this calibrates the labelled slopes by d_f′=−(16/3)g³ A_f A_f′.

As a direction control, vary the occupation probabilities of the five sweep modes about the balanced reference. Solve the same invertible trace table for the two traceless tangents below, without reading Q.

| d′ in the stated order | Squared Hilbert–Schmidt norm | Q′ from the held prices |
|---|---:|---:|
| (1, 1, −1, −1) | 487/32 | 91/4 |
| (1, −1, 1, −1) | 727/32 | −11/4 |

Both are physical through ±1/100 because the perturbation norm is less than 5/100 and the smallest reference eigenvalue is 1/17. Each has Σd′=0 and hence δ tr G=0 by the four [face identities](steady_dual.md). At the isotropic reference this keeps det G fixed **to first order**. The four area slopes coincide as unordered lists. The whole dual boundary has zero area slope in both cases. Neither total area nor the magnitude of the changes alone determines the score.

## Five stops without the recurrence premise

Start before A. Take d(k) at sweep ages k=0 through 4, after 0,2,4,6,8 further records. Use the following five rows W in time order and the same four columns as before.

    480 W =    320   −288    −80   −172
              1013   1062  −1032   −530
                95    257   −694   −198
              1532   1249  −1194   −240
               580    360   −480   −120

Then **Q=9+Σ Wₖ·d(k)**. For the proof pull back the four determinant projectors by Fᵏ with F=BA. The weighted sum plus 9I equals the ordered score operator on all five singlet columns, exactly over Gaussian rationals. This calculation uses any initial singlet, including coherent superpositions. When using the area version one needs the actual determinant at each stop.

Five is sharp for consecutive pre-A stops starting at launch with only these four probabilities and normalization. The real ranks of their Hermitian operators for one through five stops are 5,9,13,16,17. Including Q gives 6,10,14,17,17. While the rank increases, the component of Q orthogonal to the measured span is a traceless Hermitian perturbation. Sufficiently small opposite multiples around the uniform singlet give identical measured probabilities and different Q. This also excludes nonlinear inversion on that data alone. It says nothing about shorter protocols with other measurements or additional promises on the source.

### A false positive at launch

Use the [opposite-phase control](ordered_sign.md) on the determinant product of halves 012 and 345, of weight 1/34 in the balanced preparation. Apply exp(−it P₂₃) on just that branch with t=±2 atan(1/8). At launch both signs have identical ordinary name probabilities by conjugation. Even the full G agrees. The preparation need not repeat after a sweep.

| Pulse | One-stop formula outside its domain | Five-stop prediction | Held live score |
|---|---:|---:|---:|
| Minus | 12167/1326 | 10128/1105 | 10128/1105 |
| Plus | 12167/1326 | 30448/3315 | 30448/3315 |

The recovered contrast is 64/3315. If every equality has absolute error at most ε, each d costs at most 4ε. The one-stop and five-stop gains are 91ε and 95.8ε respectively, and the held comparison costs 32ε. At ε=.00005 the allowance on a difference of two five-stop predictions compared to their held readings is below the contrast. These are precision requirements for the name comparisons.

## 2b · Which mass question remains?

A sweep is an identified pair of visits. Q is a conserved reading of this occupied guide including wall terms. The oriented comparison responds to changes of shape even at zero first-order whole-area deficit. Converting Q to mass would require identifying a rest preparation, relating the score to independently calibrated stress and showing the gravity implication on a matched physical region. Neither a proper area nor an exterior gravitational field was measured here.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -W error -m "$m.face_score"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_face_score"
~~~
