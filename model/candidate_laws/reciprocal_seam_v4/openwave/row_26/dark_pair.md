# Which two steady directions escape the charged visitor?

**Every charged return can agree, even for orthogonal steady inputs.** Two retained neutral labels at one holder supply the two missing real numbers. This concerns the full steady calibration. On the smaller exterior-matched family the ambiguity is absent.

[Exact vectors and check](dark_pair.py) · [Visitor and label tests](test_dark_pair.py) · [Rank certificate](probe_rank.py)

Use entry 1235 of the [six neutral holders](../row_23/neutral_balance.md), Level 202 r13952, release `20261203-electric-seams-v1`, manifest SHA-256 `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`. These are simulated follow-ups with supplied coherent preparation and readers. Begin before B on three uppers and three vacancies. Steady means invariant under F=AB, B first, on the **unprobed** line.

## 1 · The missing comparisons

Interchanging 0 and 4 everywhere leaves all electric prices and swap turns unchanged, including after [adding a charged visitor](probe_guide.py). Every measurement that respects this interchange has the same statistics on complementary preparations. This includes all terminal charged locations, even adaptive charge records when the instruments themselves preserve the symmetry. A stock-sensitive intervention or an extra unflipped neutral reference need not respect it.

In lexicographic word order the two Gaussian-integer vectors X,Y in the calculation satisfy

    FX=−iX,  FY=−iY,   ‖X‖²=36,  ‖Y‖²=56.

X changes sign under interchange and Y is fixed. Every other sweep eigenvalue is simple. Reduce the monic characteristic polynomial of 32F modulo 65537 with i mapped to 256. The gcd with its derivative is exactly x+8192. By Gauss's lemma the monic gcd in characteristic zero has Gaussian integer coefficients, hence divides both reductions with its degree intact. The explicit pair already accounts for this repeated root.

Thus among 22 real steady Hermitian directions (trace included), exactly two change sign under interchange. They have form z|Y⟩⟨X|+conj(z)|X⟩⟨Y|. The other 20 are the eigenline weights in this parity basis, with 19 free at fixed trace. Together with the visitor's certified rank this identifies the whole kernel. Q also respects interchange.

## 2a · One additional local schedule

On fresh **visitor-free** copies holder 2 (1370901768) retains its label at release and after two continuing writes, using the [retained-label instrument](local_price.md). Call the four joint frequencies p in order 00,04,40,44. The four effects E give ⟨X|E|Y⟩ equal to (8−i,i,−i,−8+i). The interchange-even component cancels in

    p₀₀+p₀₄−p₄₀−p₄₄ = 32 Re z,
    p₀₄−p₄₀ = −4 Im z.

For the orthogonal pair (X/6 ± iY/√56)/√2 the latter is ∓1/(3√56). Errors below .022 per joint frequency preserve its sign. Keeping the first answer matters. All simultaneous single and two-site label histograms agree at either unprobed cut. Two consecutive retained labels at any one holder also miss this imaginary direction. But even the unprobed 000 rate on exterior slots 1,2,5 distinguishes the pair, since that projector has cross entry 1+i. They therefore do not challenge the exterior-matched result.

The additional comparison recovers information about preparation. It supplies no geometric area, clock calibration or force.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_dark_pair"
~~~
