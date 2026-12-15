# How far does a balanced pair survive?

**At release all five neighbouring pairs balance their two entropy changes, with a coefficient fixed by the exchange action. Four frequencies on two stops rule out keeping this balance on every pair for any mixture of the six-colour singlets.** A [partition into triples](three_balance.md) behaves differently.

[Exact readings](pair_balance.json) · [Certificate](pair_balance.py) · [Native checks](test_pair_balance.py) · [Ordered comparison](ordered_sign.md)

## 2a · Two ways to read the same label

Use the [six-holder follow-up](six_radii.md) on Level 4, release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. Keep the parked lower charges and exterior. Observers 288, 291, 290, 481, 483, 480 are 0 through 5. On each holder's continuing records A serves 12 and 34, then B serves 01, 23 and 45. Count waits. Supply a common colour basis and identical launches on fresh copies for each stop. No earlier measurement is made.

On three colours take the signed sum over the six permutations of 123, normalized by √6. Supply one such determinant on 024 and another on 135. Any two neighbours therefore sample independent uniform colours at launch. Every turn preserves their global SU(3) singlet sector. All the comparisons below can use the six names recorded in one basis per trial. They require repeated preparations.

* For pair ij let p be its odd exchange frequency. A common rotation leaves the preparation invariant, so the pair is uniform within its even six and odd three components. Exactly three of the six even names agree. Thus **p = 1 − 2 Pr(same name)**. A calibrated exchange analyser gives a second method.
* The four remaining observers can calculate p by **adding their six odd frequencies and subtracting three**. The operator identity is checked on every singlet column. It also follows by summing pair signs. The five odd probabilities incident on each holder sum to three, and the sum on all fifteen pairs is nine. Removing both incident sets leaves 3+p. For a sharp complementary sector measurement use the spectral projections of that sum. The six separate signs need not commute.

## What the entropy measures

Use only colour comparisons invariant under common rotations within each side of the partition. The pair's algebra distinguishes the two exchange sectors. In a total singlet, the other four carry their conjugates, with multiplicities two and three. In each sector the representation indices on the two sides are maximally entangled. The other side holds the remaining multiplicity information. The five-dimensional decomposition is therefore a concrete instance of the [finite sector identity](sector_area.md). The log dimension is the representation contribution, as in [Donnelly's entropy decomposition](https://arxiv.org/abs/1109.0036). No curved metric is assumed.

In nats, with H the binary entropy, write

    S_comparison = H(p),     Z = (1−p) ln 6 + p ln 3,
    S_pair = H(p) + Z = ln 9 − D(Ber(p) ‖ Ber(1/3)).

At the independent determinant launch p=1/3 on every neighbouring cut. This is a maximum on all admitted singlet perturbations. The exchange part of a visit on that pair is w=(π/2)p radians after subtracting the common electric term. It follows that

    δS_comparison = −δZ = ln(2) δp = (2 ln 2/π) δw.

The right side compares an active visit at the indicated stop, or a separately calibrated visit on a fresh copy. To see a nonzero change, supply normalized amplitudes proportional to (I+t P₂₃) times the launch, where P₂₃ selects odd. This is a change of preparation, with no rejection of trials. The two central observers find p=(1+t)²/[2+(1+t)²], slope 4/9 at zero. The [routed test](ordered_sign.md) shows what extra comparison recovers ordering. The fully mixed pair itself has zero modular gap, so this binary derivative does not supply the [clock calibration](pair_clock.md).

## How little is needed to test persistence?

| Stop | 01 | 12 | 23 | 34 | 45 |
|---|---:|---:|---:|---:|---:|
| Launch | 1/3 | 1/3 | 1/3 | 1/3 | 1/3 |
| After A | 2/3 | 1/3 | 5/6 | 1/3 | 2/3 |
| After A and B | 2/3 | 13/24 | 5/6 | 13/24 | 2/3 |

An alternative launch cannot keep all pairs at their maxima. Write Pᵢⱼ=(I−Swapᵢⱼ)/2 and use the native turn I−(1+i)P. In the full six-holder singlet sector the sum

    P₁₂ + P₃₄ + P₂₃ + A† P₂₃ A

has eigenvalues 3/2, (5±√3)/2, 5/2 and 3. Accordingly at least one of these four odd rates is **at least 3/8**, a separation of at least 1/24 from balance. Errors below 1/48 per odd rate separate the two predictions even with symmetric tolerances. If only live pairs can be sampled, sum their seven frequencies over A,B,A. The minimum eigenvalue is 3, so at least one is at least 3/7. The comparisons refer to undisturbed histories with a common launch across stops.

The [calculation](pair_balance.py) restricts the exchange operators to five independent determinant tensors in the 90 words with two of each colour. The SU(3) singlet has dimension five by the hook lengths of shape (2,2,2). The calculation checks the exact characteristic polynomials, retaining the tensor Gram matrix. The [native test](test_pair_balance.py) compares all five columns through three continuing records, including internal squared flux 31. The fixed exterior contributes only a common phase. The bounds apply to this stock and chart. With four distinct determinant triples contributing one member apiece to sites 1 through 4, those four sites can start maximally mixed and stay so through A. The four-frequency inequality cannot be exported to arbitrary larger stocks.

This answers a question about saturation with fixed labels, leaving the physical area of a rest ball and the calibration of material stress open.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$m.pair_balance"
.venv/bin/python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$m.test_pair_balance"
~~~
