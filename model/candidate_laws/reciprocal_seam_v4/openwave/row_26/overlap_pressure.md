# How can two regions recover the mechanical pressure?

**Change the common colour frame in one triple. Ask the other triple just whether its score is zero.** This gives the shared pair sign on arbitrary inputs. One exchange cycle before the comparison gives the remaining sign needed for the force at a bend. The inferred vertex reading at 290 is +.02739 in the survey preparation. Writing a band record too early would give −.04988 with the same score probabilities.

[Raw rates](overlap_pressure.json) · [Calculation](overlap_pressure.py) · [Operator and flight checks](test_overlap_pressure.py) · [Stationary control](pressure_control.md) · [Passive comparisons](shared_scores.md) · [Measured action](bend_action.md)

## 2a · The two questions

Use 288–291–290–481–483–480 numbered 0…5 on the [Level 4 occupied guide](six_radii.md). Release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. Keep equal charges and a fixed exterior. These are calculated follow-ups on matched launches. Start before B on 01,23,45 then alternate with A on 12,34. Count continuing records including waits. Stop at the desired visit. Terminal operations are supplied analyser settings. Use fresh copies for incompatible questions.

1. On 123, ordered as 291–290–481, record the four score probabilities s,l,h,a in increasing order. Their values are 0, (3−√3)/2, (3+√3)/2, 3. Let q₂ be their mean score. Keep the [individual labels](survey_kernel.md) for entropy comparisons.
2. On other copies choose j=0,1 or 2. Perform j cycles R=S₂₃ S₁₂ on 123, then actively rotate all three by the **same** change of colour frame, keeping the analyser on 432 fixed. At 432, ordered as 483–481–290, ask whether the final score is zero. Keep every pass and miss. The cycles are booked full exchanges or the corresponding terminal permutation. Do not write which score band 123 occupied before this question.
3. For each j average the pass rate equally over the nine frames Xᵐ Zⁿ with m,n=0,1,2. Here X moves each colour to the next cyclically and Z multiplies colour k by exp(2πik/3), numbering colours from zero. Denote these rates by zⱼ. The following equalities predict the three odd probabilities of the original pairs.

       p₂₃ = 1−9z₀/5,     p₁₃ = 1−9z₁/5,     p₁₂ = 1−9z₂/5.

Reflect all four slots for the measurement at 481. Readings to be compared are joined by setting and launch, without a common clock beyond the stated appointments. In the [receipt](overlap_pressure.json) divide frequencies by 10¹⁰. Each `zero` array lists cycles then frames. The two sides have their own copies.

## 1 · Why the change of frame works

The zero-score effect is the projector onto fully symmetric triples at either cut. Its partial trace over 4 is 5/3 times the even projector of 23, by summing the six permutations. A common rotation on 123 is equivalent for this question to its inverse on 4, by common rotation symmetry of the detector. Averaging over Z removes off-diagonal entries and averaging over X makes the three diagonal entries equal. This replaces 4 by an independent uniform trit in the measured expectation, for arbitrary correlations with the other holders. Division by three gives the pass probability 5(1−p₂₃)/9. The cycles move 13 then 12 into the input positions of 23.

The nine frames suffice and are minimal for exact erasure by a classical mixture of reversible one-trit frame changes. On half of a maximally entangled pair, complete erasure gives rank nine and each unitary image has rank one. Even requiring just the symmetric flag to have the stated average for every input forces this erasure on 4. Trace the identity over one of the other two slots. The remaining symmetrizer is proportional to I+Swap. Its swap coefficients span the whole matrix algebra, so the channel is fixed on every matrix unit.

There are simpler operations if frame rotations are inconvenient. Discard 4 and supply an independent uniform colour, or measure 4 twice in two mutually unbiased bases without selecting either result. Either procedure implements the same channel. The checks include the second procedure. These operations can change the preparation for the question on 432. They leave the input pair on 23 unchanged.

## 2a · Recover the pressure, current and bend reaction

Write D=√3(h−l)/2 for the ordered correction in the detector's own orientation. For both layer orders q₂=p₁₂+p₂₃+p₁₃+D. After at least one visit, the two adjacent terms are the previous and current active probabilities at 290. An active turn preserves its own odd probability. Hence the [vertex reading](bend_action.md) is

    T₂ = p₁₃ + D = 1−9z₁/5 + √3(h−l)/2.

This needs just one pooled zero test in addition to the two mixed frequencies. It is the coefficient of a bend reaction in the measured action. It differs from the active face pressure −2p₂₃ at B. No inference of the physical motion of a support is made.

At A the shared current J₂₃ is q₂(before)−q₂(after), independently q₃(after)−q₃(before). At B the incoming and outgoing currents J₁₂,J₃₄ are respectively the increase of q₂ and the decrease of q₃. The remaining interior currents vanish on the active faces. These are the [same local balance equations](stress_balance.md) and hold at both origins. The two regional instruments thus recover all currents touching the two central holders and both vertex readings. Multiplying by the measured link displacements gives the [link momentum](bend_action.md). Its change follows by differencing. On the held moving launches the currents on 12,23,34 over the four visits and both central reaction coefficients agree with direct, independently read active and isolated comparisons. The transfer to 480 on 45 falls outside these two instruments.

### The effect of writing an extra record

Use the [survey preparation](survey_kernel.md) with B next. Compare with first recording whether 123 has score below 3/2, ignoring the answer. This second procedure preserves the four local score probabilities but removes a coherence between the mixed sectors.

| Preparation | z₀ | z₁ | z₂ | q₂ | T₂ |
|---|---:|---:|---:|---:|---:|
| Original | .48277949 | .42991681 | .50583613 | .24788493 | +.02739304 |
| Early band record | .47284414 | .47284414 | .47284414 | .24788493 | −.04987617 |

For the early record, T₂ denotes the vertex formula on the changed input, or the value for its unmeasured backward continuation. A real intervening apparatus has its own exchange with the holders. An absolute error ε in each pooled rate costs at most (9/5+√3)ε in T₂. Errors below .007 per probability distinguish the two signs for this calibration. No sampling budget is assumed.

**Why permutations alone fail.** On four slots take two odd pairs in two colours. Pair 12 with 34 on one launch, 14 with 23 on the other. Every three-slot subset contains a whole odd pair. Alternating outcomes are impossible in two colours and a real launch has zero ordered correction. Thus every four-score histogram on these slots after any permutation is (0,1/2,1/2,0). But p₂₃ is 1/4 or 1, giving z₀=5/12 or 0 after averaging the frames. The [stationary test](pressure_control.md) gives a stronger control in a neighbourhood of the survey preparation.

## 2b · What this establishes

The [band algebra](score_algebra.md) retains a modular comparison locally. The cyclic permutation and common frame change commute with the first region's flag. The **readout occurs on the overlapping region**, so its pulled-back effect need not commute with that first flag. This accounts for the response to writing the flag early. The pressure can be inferred from the same material on equivalent preparations without asserting that the full pressure operator belongs to either restricted algebra. The spatial profile, variation of proper lengths, and boundary support are separate physical hypotheses.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$p.overlap_pressure"
.venv/bin/python -B -m pytest -q --pyargs "$p.test_overlap_pressure" "$p.test_pressure_control"
~~~
