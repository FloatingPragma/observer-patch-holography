# A scalar gain from repeated local returns

**Six returns give the scalar action p₀m to within .000020m on these two fields, without randomizing the neutral slots.** Each return is allowed 256 sweeps. Every timeout counts as zero. With no timeout the orientation dependence vanishes in the limit. The initial two-mode weight m survives.

[Simulated records](return_limit.json) · [Calculation](return_limit.py) · [Independent checks](test_return_limit.py) · [First return](../row_26/return_frame.md) · [Averaging choices](slot_pairs.md)

## 2a · Monitor the same three flags

Use [Level 202 group 4077605815](../row_26/member_duration.md), radius 13,952, release `20261203-electric-seams-v1`, manifest SHA-256 `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`. These are follow-ups on registered links. Keep the supplied preparation, field, matching and projective instrument. After each AB sweep, two continuing records including waits, homes 0,2,3 each report presence of a lower. Resolve these three flags, preserving all alternatives within each answer. The next 000 is a return. Continue on the **same material** through six returns with no sign test, slot read or reset between them.

At the sixth return read one of two detectors on separate copies.

* The 02 odd rate is the probability of the first difference mode.
* Start the [finite delayed action detector](../row_26/member_duration.md) afresh, without further monitoring. Score excess over a fresh intact reference. Use the same random delay law in every case. This detector adds up to 8,188 unmonitored sweeps and one final sweep.

A trial with any gap above 256 sweeps scores zero, including zero excess. No rate is divided by the completion fraction. Monitoring takes at most 3,072 continuing writes per holder per attempt. With the delayed action detector the maximum is 19,450 before readout. These supplied follow-ups can run beyond the archived window. If the homes cannot stop jointly, use separate copies for each candidate terminal sweep from 6 through 1,536. Monitor up to that sweep, apply the preset detector, then score only the joint event of a valid sixth return there and the detector result. Weight the intact subtraction by the same valid sixth-return indicator. Sum the disjoint joint means. This uses more copies and keeps detection independent of early reports. Error tolerances below concern the sums.

## Why convergence follows already from two sweeps

Let R sum all first-return alternatives. As [proved for this monitor](../row_26/return_frame.md#why-the-local-return-has-no-other-stationary-orientation), eventual return is certain, R preserves trace and identity, and every return amplitude respects the uniform mode s and the two difference modes Q. Fresh sweeps after a return implement the same channel. The three short histories below have amplitudes proportional to the indicated unitaries, with Tᵢⱼ=(I+i Swapᵢⱼ)/(1+i).

| Flags in 0,2,3 order | Turn on vacancy slots | Field 0 probability | Field −1 |
| --- | --- | ---: | ---: |
| 000 | T₀₂ | .125227 | .125025 |
| 001 then 000 | T₀₂² | .007827 | .007814 |
| 111 then 000 | T₂₃ T₀₂ | .015568 | .015619 |

For 001 only the 35 contact moved a lower. The second A must leave that lower pattern unchanged for the final B to undo the move. This lets 02 turn again. For 111 all three lowers moved and the two neutral slots at 45 now correspond to 2,3. The other factors are scalar because the electric price and charged transfer do not distinguish neutral labels. The test checks the full return blocks.

On Q a traceless Hermitian comparison transforms as a three-vector under conjugation. Each turn is a quarter rotation about its odd axis. The two axes have dot product −1/2 since the squared overlap of their odd vectors is 1/4. For a unit vector after the first turn, the sum of squared displacements under the two possible extra turns is at least one. Indeed the sum of the two squared axial projections is at most 3/2 and each displacement square is twice one minus twice its squared projection. For coherences between s and Q the same bound follows from (T−I)†(T−I)=2P_odd and the least eigenvalue 1/2 of the sum of the two odd projectors.

Let the three probabilities be p,q,r and w=p+q+r. The squared norm of their weighted sum on unit input is w² minus the sum of the pairwise squared distances times the respective probability products. Hence it is at most w²−p min(q,r). After removing these histories the remaining channel, divided by 1−w, still preserves trace and identity and contracts the Hilbert–Schmidt norm by the operator Schwarz inequality. With p>.12, q,r>.007 and w<.15, the full contraction factor is at most

    1 − w + √(w²−p min(q,r)) ≤ 1 − p min(q,r)/(2w) < .9973.

Thus Rⁿ converges to (1−m)ss† + m QQ†/2 on a normalized input. This conclusion uses the short probabilities and the structural turn relations. The bound is deliberately conservative.

## A faster bound from four pilots

Start on Q with the equal mixture and the positive X,Y,Z Pauli pilots in the [three-slot convention](../row_26/response_ranges.md). For first returns through h sweeps, measure the match rate t, joint odd rates a,b,c on 02,23,30 and the [ordered imaginary comparison](../row_26/neutral_collision.md) j on terminal copies. Failures contribute zero. The returned Bloch coordinates are

    v=(2(c−b)/√3, −2j/√3, 2a−t).

Subtract the equal pilot from the other three rows to get the mass differences d and the spatial matrix M. The worst missing probability is τ=1−t_equal+‖d‖. All later returns form a positive map whose trace on each unit preparation is at most τ. Splitting a traceless input into positive and negative parts bounds the late contribution to its trace norm by τ times the original norm. On a traceless qubit this norm equals the length of its vector. The complete first-return contraction **on Q** is therefore at most ‖M‖₂+τ.

| Horizon | ‖M‖₂ below | τ below | Total below |
| ---: | ---: | ---: | ---: |
| 8 | .233 | .622 | .855 |
| 32 | .238 | .207 | .445 |

The checks use rational principal minors for the rounded rates in both panels. An error ε on each of the five reported means per pilot costs below 4ε in v, hence below 14ε in the matrix norm and 5ε in τ. These bounds include rounding when ε includes it. This use of later outcomes is a bound on the **eventual** channel. Stopping each return after eight sweeps would instead lose most trials.

## Test the finite detector directly

For either final score write y₀ for the equal pilot and d for the other three means minus y₀. The worst error from a scalar target c on unit Q inputs equals |y₀−c|+‖d‖. This uses linearity of the entire capped trial. Both final effects vanish on the uniform sector and have no cross-sector matrix elements. Thus for an arbitrary launch multiply the errors by m, including launches coherent between sectors. Here p₀ is half the trace of the recurring action on Q.

| Six returns, cap 256 each | Field 0 | Field −1 |
| --- | ---: | ---: |
| p₀, radians per matched record | .33250003 | .34634376 |
| Worst missing probability on Q | .00004335 | .00004349 |
| Worst odd error from 1/2 on Q | .00003038 | .00003039 |
| Worst delayed error from p₀ on Q | .00001887 | .00001961 |

The calculation composes unnormalized return maps. An independent check propagates each terminal effect backwards through all six capped returns. Errors ≤10⁻⁵ per aggregate pilot mean add at most (1+2√3)·10⁻⁵ to the relevant bound. Uncertainty of p₀ is additional. The missing probability listed is for Q alone. The uniform mode can time out too but contributes no odd or excess signal. As controls, one return at cap 256 still distinguishes the opposite Z pilots by more than .159 in odd rate. Six returns at cap eight miss the target 1/2 by more than .49 on some launches.

**Scope.** The detector changes the preparation through monitoring. The conserved action of an undisturbed release is a different comparison. The equal-mode limit gives a scalar **mean** and retains m. It neither selects an entropy reference across weights nor proves that a field uses this gain. The original directional measurements must be obtained on separate copies. A physical identification of the cuts, proper intervals and the scalar covariance remains open.
