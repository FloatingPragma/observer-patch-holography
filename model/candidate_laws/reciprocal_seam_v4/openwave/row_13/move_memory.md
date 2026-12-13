# What survives the record of a move?

**The moving nine can carry a two-level quantum signal even after observers record the three charges and the direction of motion.** A receiver comparing two such releases can distinguish this from a substitute that measures the incoming signal and rebuilds a fresh one. Failure to repeat the same tags forever is compatible with retaining that information.

[Crossing trial](whole_move.md) · [Bounds on repetition](whole_sweep.md) · [Comparison data](move_memory.json) · [Simulation](move_memory.py) · [Checks](test_move_memory.py)

## A measurement on matched copies

Use the [neutral](mobile_nine.md) and [positive](../row_14/mobile_charge.md) simulated releases on ten holders from 1557806147 to 1557806862, companion 1557806145 parked to the left. Level 202 radius 7,904, release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`, supplies the guide. Keep the zero exterior, parked faces and registered A,B,C,D contacts. Compare the same continuing record counts including waits.

Use the two supplied low lines of **one** charge preparation as a qubit. Choose the first input uniformly among the two lines, both normalized sums with relative sign ±1 and both with relative phase ±i. Independently prepare a second guide with the same input or its orthogonal partner. Keep the setting private from the guides and detector. The task is to retain this additional signal. The direction and three charges alone are classical records.

1. On each guide perform the [two-record test](whole_move.md) across C. Retain the same three ordered charges and even signs at both readings, a change of centre and rejection of every contiguous singlet cut twice.
2. Require matching successful records in both guides. There are six possibilities j, the direction and the minority charge's position. Allow any equal number of further free visits on both guides.
3. Compare the **entire moving registers** by a joint swap, including field writes, and score one for the odd result. All other attempts score zero. Use the same detector for both input settings.

This is a supplied coherent comparison. The two releases must be independent given the chosen inputs until the comparison. No phase or address read inside a successful answer may be leaked to another record. The comparison was designed with the earlier rates known.

## Why a classical substitute fails

Write Bⱼ for the unnormalized map from a single qubit to the moving register on record j, and Hⱼ = Bⱼ† Bⱼ. Later identical free visits preserve Hⱼ. A common waiting time before the first record just rotates the qubit axes, preserving determinants. For equal inputs the two outputs coincide and the odd probability vanishes. For orthogonal inputs u,v the contribution including the chance of both successes is

    (‖Bⱼu‖² ‖Bⱼv‖² − |⟨Bⱼu,Bⱼv⟩|²)/2 = det(Hⱼ)/2.

If either release measures and rebuilds from classical data, any final positive event pulls back to a sum of positive product effects M ⊗ N on the two inputs. Indeed each classical outcome supplies the first effect and a fixed output. Contract the final comparison against that output and pull it through the second guide for the other effect. Losses, recorded successes and arbitrary output choices can be included. Averaging the six settings gives

    2 mean(ρ ⊗ ρ) − mean(ρ ⊗ (I−ρ)) = SWAP/2.

Every product effect scores tr(MN)/2 ≥ 0 on this difference. Thus p(orthogonal) ≤ 2 p(equal) on any such substitute. Copying the line index on both guides and discarding the copies saturates this inequality. The chance of different copied indices averages 2/3 for orthogonal inputs and 1/3 for equal inputs. That control leaves the original sharp-line crossing rates unchanged. Two separated, ordered alternating colour triples instead fail the first even-sign test.

The test excludes a classical replacement of the whole signal in either path. It allows coherent recoupling, a record carried elsewhere within the compared registers or a temporary division followed by reunion. It gives no permanent names to individual constituents.

## How much coherence can be seen?

| Joint odd frequency on orthogonal inputs, per original pair | N | P |
|---|---:|---:|
| Whole moving registers, simulation | .000044657 | .000086113 |
| Lower bound with the single-guide tolerance below | .000044 | .000085 |
| Also require the original low lines, simulation | 1.045 × 10⁻⁸ | 3.840 × 10⁻⁸ |
| Lower bound with that tolerance | 1.6 × 10⁻⁹ | 2.6 × 10⁻⁸ |

**Further actual motion.** In the first comparison, require k further [reversals](whole_sweep.md) in both arms, with the same ordered answers and all cuts rejected after every visit. Each reversal maps the twelve possible incoming layouts with squared minimum singular value above .016. Consequently each Hⱼ after k reversals is at least .016ᵏ times its original value as a quadratic form. Both eigenvalues obey this inequality. The joint odd lower bound therefore retains a factor .016²ᵏ, with all failures counted. Only the unrestricted comparison inherits this estimate. The predicted rates can easily fall below experimental resolution.

**One-guide recovery.** If an exact, record-dependent coherent receiver is supplied, it can recover an arbitrary qubit on over .0067 of N trials or .0127 of P trials. This counts the first successful move, with no extra reversals. For each j use the contraction √λⱼ Bⱼ⁺ where λⱼ is the smaller eigenvalue of Hⱼ and + denotes a pseudoinverse. With a later wait include its known propagation in Bⱼ. This returns the original qubit with probability λⱼ per launch in that branch. These probabilities add. This is also optimal for exact heralded recovery when j was recorded. A successful linear map taking every qubit to itself up to a scalar must be scalar on the two-dimensional input, by testing the two basis vectors and their sum. This applies to each accepted Kraus operator since the total accepted output must be pure for pure inputs. Testing the weakest input for that branch then bounds its combined rate by λⱼ. The odd comparison needs neither this inverse nor a known delay beyond matching the copies.

## Does the signal return to the low-price family?

The stronger detector also requires both registers in the **same two-dimensional source space** at the terminal offset. Its projector commutes with the joint swap. If Y contains the two freely evolved reference columns then replace Bⱼ above by Y† Bⱼ. Advancing both by the same free visits leaves this overlap unchanged. This comparison uses a supplied coherent whole-guide projection. The third and fourth rows of the table concern a single crossing in each arm, with any equal free delay afterwards. On just one guide summing the smaller eigenvalues gives a lower bound on recording the move and passing that projection of .0000079 on N and .000109 on P, for any input.

An ideal coherent success in the low space can be followed by a fresh duration comparison on the retained guide. At every offset the [source lines](../row_14/mobile_charge.md#which-ordering-survives-the-reference) have stationary duration price below 3.069 on N or 3.206 on P. The respective [N](mobile_nine.md#price-below-independent-neutral-divisions) and [P](../row_14/positive_split.md) independent alternating-fragment floors exceed 4.105 and 4.145. Use radians per four counts omitting the constant parked cut throughout, or add 1/3 to both P prices. A preparation wholly in the [same-contact vacancy division](singlet_cuts.md#a-price-bound-with-the-contacts-still-on) cannot reproduce that low mean on the calibrated sector. An individual split reading is still possible.

For the low joint odd event itself, each retained guide has *equal* weights on its two lines. The antisymmetric subspace of two copies of a two-dimensional space is one-dimensional, with marginal I/2. With a Lüders projection leaving that answer intact, this predicts a subsequent [neutral charge measurement](../row_14/mobile_charge.md#which-charge-appears-at-which-distance) above .105 e on the central seat, below −.330 e at distance two, and positive again at distances four and five. On P the two-link mean exceeds .069 e. These conditional predictions follow from the receiving projection. The evidence about transmission lies in **how often the same and orthogonal inputs reach it**. It gives no price for the discarded copies, no uninterrupted low-price history, no work of separation and no rest-mass ordering.

## Verification and sensitivity

The [receipt](move_memory.json) gives frequencies in trillionths. Each `first` gives the single-guide success probabilities a, b, x, y for the two lines and normalized sums with relative amplitudes 1 and i. These reconstruct Hⱼ with diagonal a,b and upper entry x−(a+b)/2−i[y−(a+b)/2]. The `odd` columns give the independent two-copy calculation for equal and orthogonal inputs. The script uses an orthonormal basis of the output span to evaluate the antisymmetric port. The tests reconstruct its determinant prediction by integer comparisons. Summing the six labels counts every j, with each missed joint event scoring zero.

Use the [one-move](whole_move.md#cross-checks) calibration of .00002 operator error per reconstructed Hⱼ, separately assuming the same accuracy for the extra low-space projection. Subtract this from each eigenvalue, clipping at zero before taking products. The identity p(equal) = 0 assumes identical, pure conditional maps with no hidden branch marks. The determinant prediction assumes that same model. In a direct test use the two measured frequencies instead, including their errors. An absolute error ε on each frequency costs at most 3ε on the witness. The bounds allow ε = .00001 for the first comparison and 4 × 10⁻¹⁰ for the low comparison. These are resolution requirements. No sample at that precision is claimed.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_13
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_whole_sweep" "$p.test_move_memory"
~~~
