# Can the end score restore a common Gibbs calibration?

**Adding the score of holder 288 is the unique correction by its adjacent odd rate that transports through A. It still fails at every wall temperature.** The two central triples force a difference above .15065 between neighbouring odd rates. The corrected Gibbs family allows less than .14. A stronger test on the specific preparation rules out *all* linear combinations of the three pair signs and chirality.

[Calculation and checks](test_order_wall.py) · [Common preparation](exterior_balance.md) · [Uncorrected limit](order_limit.md) · [Pressure](pair_pressure.md)

## 2a · A test independent of the remaining preparation

Use the same simulated Level 4 guide, release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. Number 288–291–290–481–483–480 from zero. Count every continuing record, including waits. Before B measure odd rates on 01 and 12 on fresh copies. Compare twice the common-basis mismatch rate minus one. Assume a two-visit periodic reference with the two central ordered triple targets before both visits at β=2 ln(2)/3. Write p=.24205256 for each central odd rate and d=−.15065131 for the [central commutator mean](order_limit.md).

By [momentum balance](pair_pressure.md), the mean pressure on 23 is p+d. At the left wall A contributes zero and B contributes twice the 01 rate. Their average must equal the pressure on 23 since the momentum of 0 through 2 repeats. Thus the B rates are p₀₁=p+d, p₁₂=p. This part does not require reflection symmetry, nor a particular choice of stationary modes.

### Which correction survives the visit?

Put L=P₀₁, R=P₁₂, F=P₀₂, C=L+R+F, D=2i[L,R] for P=(I−Swap)/2. The wall triple has ordered score C−D at A and C+D at B. In A only T=T₁₂ acts on this triple. Direct multiplication gives

    T (C−D) T† = R+2L,      T L T† = (L+F+D)/2.

Try a Gibbs logarithm proportional to the ordered score plus λ L, allowing separate temperatures and corrections at both stops. Conjugate the A logarithm by T and compare with B up to a scalar. The symmetric sector fixes the scalar. The R coefficient forces identical inverse temperatures. At nonzero inverse temperature the F and L coefficients then force λ=2 at both stops. This is precisely the combined native score of holders 0 and 1. At infinite temperature both rates would be 1/3.

### Why even a separate wall temperature fails

Write H=C+D+2L. Its eigenvalues on symmetric and alternating inputs are 0 and 5. On the 16 mixed directions (H−5I/2)²=7I/4, with both signs equally frequent. There tr[(R−L)(H−5I/2)]=−12. Put k=√7/2 and t=k β_wall. The difference predicted by this Gibbs family is

    ⟨R−L⟩ = (12/k) sinh t / [10 exp(5t/√7) + 16 cosh t + exp(−5t/√7)].

It is nonpositive for t≤0. For t>0, divide the numerator by .14, subtract 16 cosh t and multiply by exp(−5t/√7). Where the result is positive, 32<6/(.14 k)<33 and 5/√7>7/4 bound it above by

    25 exp(−3t/4) − 40 exp(−11t/4) ≤ (200/11)(15/88)^(3/8) < 10.

The maximum follows by differentiation. Thus ⟨R−L⟩<.14 for all temperatures. The required difference is −d>.15065. Even .005 absolute error per odd rate separates the readings with the central targets exact.

## Which extra comparison does this preparation require?

For the [specific positive mixture](exterior_balance.md), the replay traces out the other three holders on every calibrated column and averages the 186 common frames. Both ends agree in inward order. The following values hold on both stops. Read the chirality contribution as the ordered score minus the sum of the three odd rates, using the isolated turn on another copy. Use the [alternating-sector analyser](pair_triple.md) for the final column.

| 01 | 12 | 02 | Ordered chirality | Alternating probability |
|---:|---:|---:|---:|---:|
| .091401256 | .242052563 | .183358873 | −.091957617 | .003336575 |

The 02 value depends on the preparation. As a numerical control add 1% of the one-marker mode proportional to (+,−,−,+,+,−). All A links see equal amplitudes and all B links opposite ones. Retune the six original weights by the same linear constraints. All six old weights stay above .0174, the central inputs remain unchanged to 10⁻¹⁴, and 02 rises to .185187.

Let m be the mean of the three odd rates, c the signed chirality in the table and a the alternating probability. The common frame average makes the triple rotation invariant. On the symmetric sector its probability per label is s. On the mixed sector it has eight copies of a two-dimensional matrix with eigenvalues u±v. The five measurements give

    s=(1+a−2m)/10,       u=(m−a)/8,
    v²=Σ_pairs (pᵢ−m)²/96 + c²/192.

Indeed on one mixed copy the three centred pair projectors have squared Hilbert–Schmidt norm 1/2 and mutual inner product −1/4. D is orthogonal to these with squared norm 3/2. Thus the traceless part is Σ(pᵢ−m)Pᵢ/6 plus c times the ordered chirality operator divided by 12. Half its squared norm gives v².

For any linear combination of I,L,R,F,D the two scalar eigenvalues on symmetric and alternating sectors sum to the trace on a single mixed copy. A Gibbs reading therefore requires **sa=u²−v²**. Instead the products are .000219812 and .000281748. The interval check keeps their difference above .00005 allowing independent errors .0001 on the five table entries.

The one extra independent rotation-invariant term is the alternating projector Π. At the central β its required coefficient is −ln[sa/(u²−v²)]/β. The numerical inverse, up to a scalar, is

    3.57473525 L + .59018278 R + 1.75296325 F ± .91088600 D + .53720290 Π.

Use + at B and − at A. Both reproduce the measured marginals within 10⁻⁹ per matrix entry. This is a fitted logarithm. [The full-colour score test](pair_extension.md) leaves no such alternating addition in its conserved local class. The result limits this entropy calibration. It does not identify a new term in the physical work.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_order_wall"
~~~
