# Which stationary sources can carry a local flag?

**At fixed longitudinal pressure, the six holders cannot vary their central score in the sectors where different flags can cross.** This holds for every preparation preserved separately by each matching and by one informative local flag read with its answers pooled. A full ensemble that also includes histories with no flag can evade the restriction. The control below gives a central repeat change of 1/80 at unchanged pooled pressure.

[Calculation](flag_pressure.py) · [Receipt](flag_pressure.json) · [All 729 input words and controls](test_flag_pressure.py) · [Bit deliveries](flag_clock.md)

## 2a · Which records to compare

Use the [Level 4 guide](../row_26/six_radii.md) from release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. These are calculated follow-ups with the exterior fixed and the common electric term subtracted. Number 288–291–290–481–483–480 from 0. A serves 12,34 and B serves 01,23,45. Count continuing records including waits.

Each holder can compare one chosen colour ray against its two-dimensional complement without resolving the complementary colours. Use the same ray everywhere. Call a hit a flag. Compare all six answers for the count n at launch, retaining every trial. On fresh copies get the [four-basis repeat](../row_26/one_visit.md) on a selected link, p = 3−4 Pr(repeat). The pressure here is the sweep-mean longitudinal pressure. Read it on 01 and compare with 12 and 23. For 1 ≤ n ≤ 5 the theorem predicts one common odd rate p on **every** pair and the profile

    E = (2p,3p,3p,3p,3p,2p),    Q = 16p,    pressure = p.

Any mixture restricted to those counts has the same relation. A change confined to 290 and 481 is impossible there. This concerns the source measured before additional message writes. A particular flag history or a replacement with a fresh bit can change the colour ensemble.

## 1 · Why one nondisturbing flag suffices

Let ρ be any preparation invariant through A and through B separately. A rank-one versus rank-two projective read at one holder, preserving ρ after pooling outcomes, means ρ commutes with that local flag projector. Each half turn T = (I+iS)/(1+i) squares to the swap S. Thus ρ is invariant under the two whole matching permutations A² and B². Their action is transitive since each neighbouring pair belongs to one matching. Conjugating the one projector gives commutation with the corresponding projector at every holder. This also justifies actually reading all flags and retaining only their count.

More generally let a single local instrument, with Kraus operators K including all outcomes, have a trace-preserving unital pooled channel fixing ρ. For local marginal I/3, preservation already implies unitality. Tensor each K with the identity elsewhere. Then

    Σ ‖Kρ−ρK‖²_HS = 2 tr(ρ²) − 2 tr(ρ Σ KρK†) = 0.

Thus ρ commutes with every outcome effect and its spectral projectors. Any nonscalar effect in dimension three has a rank-one spectral projector, giving the same theorem for a sharp read of that ray. The original noisy outcome need not report the sharp flag. This argument requires a local instrument acting alone, with no correlated memory or auxiliary channel.

### Slide the flags

Fix n. Write k = 6−n. The flag projectors split ρ into blocks indexed by flag patterns. In each block use the k remaining two-colour slots in left-to-right order. In either matching let U be the product of T on consecutive compressed slots whose two physical holders serve one another. Pairs of flags do nothing. On each unlike pair the stay and exchange amplitudes are 1/(1+i) and i/(1+i). Hence if h unlike pairs are served, the block of the matching that exchanges a specified subset of b of them is

    iᵇ U / (1+i)ʰ.

This follows because those exchanges preserve the order of the complementary slots. The diagonal block has b = 0, so commutation with the matching forces the corresponding ρ block to commute with U. Comparing the b = 1 block then makes the two ρ blocks identical. Adjacent unlike exchanges connect all patterns at fixed count. The common block therefore commutes with every compressed product U from either matching.

### Isolate individual turns

For n ≥ 1 place the k complementary slots in the first k+1 places with one flag as a hole, placing every other flag at the end. Compare a hole at r and r+1, using the matching **opposite** to the one containing that edge. For r = 0,…,k−2 the first product has one extra compressed turn T_r on slots r,r+1. The second has T_(r−1) instead when r ≥ 1, and no extra turn at r = 0. The other factors are identical and disjoint from these turns. Multiplying one product by the inverse of the other cancels them. Starting at r = 0, induction gives commutation with each T_r, hence each adjacent swap. For k ≤ 1 this is automatic.

The common block is consequently permutation invariant on its complementary colours. Together with equality across flag patterns this proves full permutation invariance within each positive-count sector, including the trivial all-flag case. It implies equality of pair readings even after an isolated turn, giving the displayed profile by [local balance](../row_26/stress_balance.md). The block proof works for any finite path with its two alternating matchings. The numerical profile above uses six holders. The test compares all matching blocks against the direct three-colour matrices and checks the induction through length nine.

## 2a · An exception with the same local colour frequencies

At n = 0 no hole is available. The [inner and dephased preparations](../row_26/six_radii.md) on colours 1 and 2 already give a counterexample with flag 3. More generally, writing o,m,i for the odd rates on 01,12,23, the only contribution to Q−16o is

    Pr(n=0) [4(m₀−o₀) + 2(i₀−o₀)].

The same argument gives Pr(n=0) [(m₀−o₀)+(i₀−o₀)] for the central score minus 3o. Thus pooled pressure can hide opposite changes in two sectors.

For an explicit test take half the copies at n = 4 with uniformly placed flags. Prepare the remaining two ordered colours as (|12⟩ ± |21⟩)/√2. On the other half use n = 0. For the plus arm choose the dephased control. For the minus arm choose the inner preparation with probability 3/5 and six identical colours otherwise. At n = 0 randomly interchange 1 and 2 globally with probability 1/2. Both arms have exactly uniform three-colour marginals. The receipt and independent matrix test give

| Arm | Pressure at n = 4 | Pressure at n = 0 | Pooled pressure | Central score | Q | Repeat at 290 on 23 |
|---|---:|---:|---:|---:|---:|---:|
| Plus | 4/15 | 1/6 | 13/60 | 13/20 | 52/15 | 167/240 |
| Minus | 1/3 | 1/10 | 13/60 | 7/10 | 107/30 | 41/60 |

At n = 4 the pair under test has unlike flags with probability 8/15 and two complementary colours with probability 1/15. Only the last case distinguishes the signs. The pooled central repeat difference is resolved with absolute errors below 1/160 per arm.

## 2b · What remains for a clock comparison

The [flag protocol](flag_clock.md) can exchange bits only for 1 ≤ n ≤ 5. A stationary central contrast independent of pressure therefore needs a separate argument linking its histories to those timing records. This exclusion concerns exact pooled preservation and the specified stationary source. It leaves open measurements with disturbance, collective instruments, time-dependent sources and alternative clocks. Neither the count nor agreement on event order supplies a gravitational lapse.

From the repository root run

~~~sh
.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_27.flag_pressure
.venv/bin/python -B -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true model/candidate_laws/reciprocal_seam_v4/openwave/row_27/test_flag_pressure.py
~~~
