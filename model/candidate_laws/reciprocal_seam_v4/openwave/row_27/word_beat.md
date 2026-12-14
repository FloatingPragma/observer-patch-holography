# Three shared colour beats separate phase winding from clock calibration

**291 and 290 resolve the same three phase increments on all five preparations.** Their signed transfer ratios follow from the first contact alone once the lines are identified. A different line on the same copies fails this prediction. Three exact common frequencies fix the relative rate of sampling a shared time even with sign ambiguity and arbitrary whole turns. The conversion of local records to proper duration remains independent.

[Reader](word_beat.py) · [Rates](word_beat.json) · [Tests](test_word_beat.py) · [Shell prediction](equal_shells.md)

## 2a · Reading the two stations

Use the Level 4 path 291–290–481–483–480, common held exterior and alternating visits A then B of the [stationary comparison](../row_26/stationary_pair.md). The receipt pins its source, chart and phase calibrations through their SHA-256 digests. These are simulated releases. Count one sweep per two continuing local records, including a wait. Start at the A origin. The [correlated reference](../row_26/contact_clock.md), random odd pair, Y, coherent ψ and erased X/Y mixture have exactly the same subsequent undriven turns. Use the stated colour charts of the launches without averaging away their orientation.

Use the [two-sign measurement](../row_26/pair_beat.md) on fresh copies. For L giving −1 on colour 1 and +1 on the other two together, first use the supplied gentle operators √[(I ± εL)/2], ε = .05, at i. Read L sharply at j after n free sweeps. This first read can disturb a copy, by less than .000626 in outcome-averaged trace distance. Keep both directions separately. From the probability p of equal signs form

    Cij(n) = (2p−1)/ε = tr[Lj Fⁿ (Liρ+ρLi) F⁻ⁿ]/2.

Stationarity gives Cij(−n)=Cji(n). No oscillating drive or reverse evolution is needed. At positive frequency ω take twice the coefficient of exp(iωn), giving a Hermitian two-by-two matrix H. In simultaneous eigenvectors of F and ρ it sums (pₐ+pᵦ) Li,ₐᵦ Lj,ᵦₐ over the pairs with sweep multiplier ratio exp(iω), with pₐ the population. Its diagonal measures the strengths at each station.

### A transfer prediction before measuring 290

Write α = asin[(5−√5)/8], β = asin[(5+√5)/8]. At each of α, π−α and β, **the entire matrix is predicted by its 291 diagonal**,

    r = (1+i) exp(iω) − i,
    H = H₀₀ [[1, r], [conjugate(r), |r|²]].

This holds for every stationary preparation on the five holders with three colours, even within degenerate multiplets. A zero strength supplies no clock.

* Follow one exceptional colour through the four exchanges. The five-dimensional permutation representation is the uniform vector and its sum-zero complement V. On V the sweep has characteristic polynomial z⁴+5iz³/2−13z²/4−5iz/2+1 by multiplying the four turns (I+iS)/(1+i). Putting z=exp(−iω) gives the four angles α, β and their supplements. For the normalized eigenvector v the waiting endpoint gives z v₀=[(1−i)v₀+(1+i)v₁]/2. Hence v₁/v₀=conjugate(r).
* On the alternating square of V each swap has only one minus direction in V. Taking the alternating square of a turn therefore gives the turn of the alternating-square swap. A wedge of two eigenvectors has multiplier the product. This realizes the six-dimensional (3,1,1) sector of the [full three-colour calibration](../row_26/full_branches.md).
* For each of the three gaps the only contributing pairs are uniform to v and u to u∧v for the three other V eigenvectors u, with arbitrary colour multiplicities. The test checks this using the calibrated multipliers, including both lines at −1. Products establish the coincident gaps exactly. Every other circular gap is more than .003 rad away.
* Under permutations of sites the five local operators transform as the uniform vector plus V. From uniform to V the only nonconstant site dependence in the matrix element is vⱼ. From V to its alternating square the only map up to a scalar is exterior multiplication by the sum-zero part of the site vector. Indeed the alternating square occurs once in V⊗V, verified by summing characters over 120 permutations in the test. Contracting u∧v against the site vector wedged with u again gives vⱼ up to a scalar. Colour multiplicities only change this scalar. Thus all matrix elements entering a gap have the same site ratio, also under coherent mixing of coincident lines.

### Resolution and controls

Use the [calibrated sweep phases](../row_26/branch_bounds.md) including the full three-colour extension. For each distinct unwanted circular distance d from the target rounded to 10⁻⁹ radians, independently choose a delay 0 or ±k with k=ceil[π/(2d)]. Split probability 1/(1−cos kd) equally between the two signed choices, with the rest at zero. Sum the delays to n. Average 2Cij(n) exp(−iωn), reversing the station order on negative n. Each unwanted term has a factor vanishing at its rounded distance. With k≤524 and distance error below 6×10⁻¹⁰ the leakage per term is below 524 times that error. Before doubling, the absolute Fourier weights sum to at most one by Cauchy–Schwarz. Equal-sign rate errors ≤10⁻⁶, leakage and a numerical allowance 10⁻⁸ give complex error below .000081 per entry. This calibrates a finite test using the known bank. The stop horizons for the three lines are 716, 706 and 1498 sweeps.

| Preparation | 291 at α | 290 at α | 291 to 290 at α |
|---|---:|---:|---:|
| Reference | .069039 | .029837 | .040935 + .019601i |
| Random odd | .052391 | .022642 | .031064 + .014874i |
| Y | .196527 | .084934 | .116527 + .055797i |
| ψ | .237013 | .102431 | .140532 + .067291i |
| Erased | .135797 | .058688 | .080518 + .038554i |

The receipt divides integers by 10¹⁰. Its columns are the two diagonals, then real and imaginary cross entries. Both diagonals exceed .0083 on each primary line even allowing the errors. Every unlabelled mixture retains each beat by linearity. Swapping the two signed cross directions preserves both local powers but misses the prediction by more than .016. At the control gap β−α, using up to 786 sweeps, det H exceeds .0012 on each input including errors. A common gap alone does not force rank one.

## 2b · What a clock interpretation would imply

Suppose each identified line samples one common nonzero coordinate frequency at both stations in a static description. The three frequencies can differ and change with preparation. Within a trial assume constant proper durations τ per record and lapse N at each station. Set z=N₂₉₁/N₂₉₀ and g=τ₂₉₁/τ₂₉₀. The ratio of true phase increments at 290 and 291 is R=z/g for every line.

**Even unrestricted exact lifts force R=1.** Put x=α/π and y=β/π. For the first beat R=(±x+2m)/(±x+2n) with integer m,n and independent signs. The supplement replaces the even offsets by odd ones. If R is positive and differs from one, these are nonconstant fractional linear functions. They cannot be identical since their numerator zeros have opposite parity. Equating them puts x in a field of degree at most two over the rationals. The third beat then gives y in the same field since its corresponding formula for R is invertible.

But 1,x,y are linearly independent over the rationals. In the field generated by √5 and i, the squares of the two cosines are (17±5√5)/32. Neither is a square there, since a positive square requires a real square root and the norm down from the real quadratic field is 41/256, a nonsquare. Their product 41/256 also lacks a square root there. Adjoining the two cosines thus allows either sign to flip independently. An integer relation among 1,x,y exponentiates to a product of integer powers of exp(iα), exp(iβ) equal to ±1. Flipping one cosine sends that phase to minus its inverse. A nonzero exponent would make it a root of unity. This is impossible because 2 sin α and 2 sin β have nonintegral quadratic trace 5/2, while roots of unity would make them algebraic integers.

**Finite precision needs a winding bound.** If each folded phase is independently known within .0001 radians and each lift is |ω+2πk| with |k|≤10, the first two beats alone give max(R,1/R)<1.000072 by integer interval comparison. This is a separate resolution hypothesis. Without a winding bound even R near two can mimic all three phases arbitrarily closely, as the test constructs.

On the exact clock interpretation, the [equal-shell prediction](equal_shells.md) requires δlog g=4.8κ for Y minus the odd pair and 8κ for ψ minus reference, per unit admixture. A preparation-independent g would exclude that conjunction for κ>0. The beats share the exchange process and by themselves supply neither a proper tick calibration nor a measured lapse. The clock placement, matched volumes, pressure correspondence and propagation of a bent signal remain separate premises.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_27
.venv/bin/python -B -m "$m.word_beat"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_word_beat"
~~~
