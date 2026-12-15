# Can the action of a relay measure pressure at 290?

**Yes, in contact units.** Compare five scheduled turns with the same sequence holding the middle turn idle. The action difference, with a correction from the two endpoint readings, gives the longitudinal pressure at 290 on **every six-holder colour preparation**. The pressure difference between outer and dephased is 1/12, even though both original neighbouring contacts have unchanged odd rates. A change of proper length has yet to be identified.

[Detector](strain_overlap.py) · [Rates](strain_overlap.json) · [Exact gate and derivative checks](test_strain_overlap.py) · [Pressure balance](pair_pressure.md) · [Scalar coupling test](work_metric.md) · [Regional calibration](joint_regions.md)

## 2a · A measurable change of the ordered action

Use 288–291–290–481–483–480 numbered from 0, Level 4 seed 2026120113, release `20261203-electric-seams-v1`, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. Keep the exterior fixed and subtract the common electric phase on equal-charge colours. A serves 12,34 and B serves 01,23,45. On the unmodified guide every holder counts visits including waits. Use fresh copies at the same selected stop.

Let a be 290's upcoming link, b its other link, c the pair 291,481. Supply two terminal programmes using isolated [registered turns](../../SPEC.md#the-local-comparison) with other contacts held. The five slots belong to the instrument. Neither programme inserts a direct contact between 291 and 481.

| Programme | 1 | 2 | 3 | 4 | 5 |
|---|---|---|---|---|---|
| Relay | a | a | b | a | a |
| Control | a | a | wait | a | a |

Immediately before each active slot, on a separate copy stopped there, the two holders compare their colours in a uniformly shared choice of the four [bases](one_visit.md). Each odd probability is 1−2 Pr(equal). Sum the five odd probabilities in the relay and subtract the four in the control. Denote this difference by Wₐ. It is an excess of material action in units of π/2. No continuing trial receives multiple invasive reads.

On other copies read the [local score](pair_extension.md) q at the original stop and q′ one ordinary visit later. Let d be the initial odd probability on a. Use the **ordinary guide**, with all its simultaneous contacts, for that later stop. Then the energy and longitudinal pressure of the [balance rule](pair_pressure.md) are

    E = Wₐ + 2d + (q′−q)/2,      S = Wₐ + (q′−q)/2.

Over successive visits the correction sums to half the difference of the two endpoint scores. For an input stationary under each layer, q′ = q. Average the two route excesses to get the two-visit pressure. On a moving preparation the mirror experiment starts from the same original input. It cannot replace the next actual stop.

## 1 · Why this follows from the exchange

Write Pⱼ for the odd projector and Tⱼ = exp(−iπPⱼ/2). Two turns are a swap. Thus the relay gives exactly T_c by conjugation and the control gives the identity. The only shortest words giving T_c with positive T₁₂ and T₂₃ alone are the two mirror programmes. The [finite test](test_strain_overlap.py) checks all 63 words through length five on the 27 triple columns. The all-equal input fixes the common phase. This minimum excludes separate whole-swap bookings and auxiliary systems.

Give every active turn in one programme the same fractional duration variation λ, using Tⱼ(λ) = exp[−i(1+λ)πPⱼ/2]. For the ordered product U, the product rule gives (2/π)iU†∂λU at zero as the sum of the odd projectors pulled back by the preceding turns. This proves the rate interpretation of W at the registered setting. No continuously tunable free turn is required to read that derivative.

The first two terms cancel between the programmes. The middle term is P_c. Each return turn contributes the new odd rate on a, since Tₐ preserves its own odd rate. Thus the operator for the difference is

    Wₐ = P_c + 2(T_c† Pₐ T_c − Pₐ)
       = P_b + P_c − Pₐ + 2i[Pₐ,P_b]
       = 2Tₐ† P_b Tₐ − Pₐ = q − 2Pₐ.

The middle equality uses [P_c,Pₐ]=[Pₐ,P_b] since C=Pₐ+P_b+P_c commutes with every swap. This proves the local result without assuming stationarity or positivity of the difference. The two extreme eigenvalues of Wₐ are (1±√7)/2. The [tests](test_strain_overlap.py) differentiate both full products and verify the centred relation on all 729 colour columns for both origins, including the motion of the other holders. Spectator correlations are allowed.

**Which duration is varied matters.** Scaling the middle slot alone gives P_c. So does (Wₐ+W_b)/2 on the same input, since T_c preserves Pₐ+P_b. Individual W readings can differ even though the two relay outputs agree.

## 2a · Independent comparisons and failures

The [receipt](strain_overlap.json) gives every match frequency. The table uses A as the original visit. The last column uses the [three-stop detector](mechanical_wall.md#2a--restore-the-same-score) with the full guide restored in the A convention. It compares the relay output with the control output. The moving signs prepare (|1⟩ ± i|3⟩)/√2 in address notation. The singlet is the [alternating-tensor control](work_occupation.md) on all three colours. The word 112311 puts 123 on the three selected holders.

| Launch | W₁₂ | W₂₃ | (q′−q)/2 | S at A | Change in restored Q |
|---|---:|---:|---:|---:|---:|
| Dephased | 1/6 | 1/6 | 0 | 1/6 | 0 |
| Outer | 1/4 | 1/4 | 0 | 1/4 | −1/6 |
| Middle | 1/12 | 1/4 | 0 | 1/12 | 1/12 |
| Inner | 1/3 | 0 | 0 | 1/3 | 1/6 |
| Even inner | 0 | 1/3 | 0 | 0 | −1/6 |
| Moving + | 0 | 1 | 0 | 0 | 1/2 |
| Moving − | 1 | 0 | −1/2 | 1/2 | −1/2 |
| 112311 | 1/2 | 1/2 | 0 | 1/2 | 0 |
| Singlet | 1 | 0 | 0 | 1 | 1/2 |

The moving minus launch exposes the endpoint correction. The two moving launches have the same P_c reading. The static controls reproduce the [two-visit pulse](work_metric.md) wherever it applies. Absolute error ε per match probability costs at most 18ε on W and 6ε on the endpoint correction. An error below 1/576 per rate therefore resolves the 1/12 contrast even using both endpoint readings.

### A modular prediction with a three-colour control

Take the [regional reference](joint_regions.md) at parameter 1/2. For the pair and triple modular operators K = −log ρ on these measured registers, omit identity terms. The independently normalized pair and triple readings give

    K₁₂₃/β − K₁₂/s₂ − K₂₃/s₂ = C − P₁₂ − P₂₃ = P₁₃.

Here β = (2/3) ln 2 and s₂ = ln(28/17). Consequently the difference of separately normalized first entropy variations predicts the **same-input mean** of the two W variations. The corresponding relative phase at π/2 predicts the complete T₁₃ relay including the alternating sector. The normalization choice is essential. For the [earlier common coefficient](joint_clock.md) the analogous difference is P₁₃−3Π_alt/2. Its π/2 evolution on 123 would give probability (2+√2)/36 of 132, where the actual sequence gives zero. These are predictions of the proposed modular identifications on this test input. No physical evolution by a logarithm of the register was assumed in the relay.

## 2b · What the test leaves open

The apparatus changes which comparison takes place. Its duration variation acts on the known exchange generators. The two routes implement the same final operation with different ordered derivatives, and the restored full score can change even when W vanishes. A physical work interpretation still needs the relation of this intervention to an independently measured strain, the contribution of the switching apparatus and the normalization in proper clock and distance units. No proper contraction, gravitational coupling or force follows from the added turn alone.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$m.strain_overlap"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_strain_overlap"
~~~
