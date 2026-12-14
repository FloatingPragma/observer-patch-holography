# Can one material stress account for both nested entropy responses?

**The two stationary probes demand incompatible radius ratios.** Moreover, one can change the five-holder modular reading while preserving the full distribution of active exchange costs at every undisturbed visit. A measurement at two different visits detects that change.

[Calculation](nested_stress.py) · [Receipt](nested_stress.json) · [Independent checks](test_nested_stress.py) · [Finite entropy comparison](nested_contraction.md)

## 2a · One calibration and a second direction

Use the [four Level 4 bridges](shared_relays.md) on 291–290–481–483–480, release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. Number links from one. All four stay live with the same exterior. A visits 1 and 3, B visits 2 and 4. Count continuing records from release. These are simulated follow-ups on supplied stationary, common-rotation invariant preparations on the two-colour-plane support. Use fresh copies for different tests. For each preparation compare to the [same reference](overlap_reference.md) before any measurements.

* The [two repeat readings](live_source.md) at 290 and 483 give the odd probabilities x and y on active links 1 and 3. Electric costs are fixed. The measured change of mean generator per count is δD = π δ(x+y)/2. Each mean is the derivative with respect to its own contact duration.
* On the middle triple 290–481–483, the branch reading predicts the entropy derivative M = 2s δ(x+6y)/7 with s = .5500725326 to displayed precision. This **does** give one action calibration. Weight changes of the link 1 and 3 exchange costs by 1/7 and 6/7 respectively and multiply by 4s/π.
* For all five, observer 481 [uses nine delays](history_entropy.md) with the same initial read and normalization to obtain the modular difference W. Both M and W are directional derivatives at the reference multiplied by the step. The receipt subtracts the baseline for each column. Its absolute middle column omits the constant part of the modular operator.

Use a 1% mixture toward the uniform comparison, then the same fraction toward the independent [second harmonic](live_source.md#what-fails-on-a-live-path).

| Direction | δD, radians per count | M, nats | W, nats | W/M |
|---|---:|---:|---:|---:|
| Uniform | .0026331655 | .0009221005 | .0055131517 | 5.979 |
| Second harmonic | −.0004925805 | .0000593854 | .0014368645 | 24.196 |

## 2b · Test the leading regional normalization

The [regional premise G2](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L253-L283) would give a leading modular response (8π²/15)ℓ⁴ δT for the same local rest stress δT in both regions. Here ℓ is the volume-equivalent radius. Suppose the two registers represent the prescribed bulk readings at one event and direction, with both volumes held fixed across perturbations. In the exact leading model W/M = (ℓ₅/ℓ₃)⁴. Even an arbitrary common gain from action to stress cancels.

At absolute error 10⁻⁶ on each unrounded repeat or return in each trial, M costs less than .00001 nats in error by the two-repeat rule. W costs less than .00007 because the sum of absolute nonconstant coefficients is below 34.516. With these allowances the first row requires a radius ratio between **1.55 and 1.58**, the second between **2.10 and 2.36**. These estimates assume the supplied calibration and omit physical correspondence errors. A finite regional model with additional errors e₃,e₅ in the directional readings must allow |W−k M| ≤ .00007 + e₅ + k(.00001 + e₃), k = (ℓ₅/ℓ₃)⁴. Spatially varying stress kernels, omitted apparatus and fields, and scale corrections need independent tests. The experiment does not establish the geometric identification or reject the small-ball limit.

## A change invisible to the instantaneous action

Take the same reference plus or minus Y/200000. Construct Y first in a two-colour plane. For F = BA, take the integer combination in [COEFF](nested_stress.py) of I and the pairs (Z+Z†, (Z−Z†)/i) with Z=(4F)ⁿ for n=1,…,5. Divide by 271488. This choice was found by imposing vanishing local partial traces. It commutes with F. Its squared Frobenius norm is 11040, so either change has operator norm below .00053 against the [proved reference floor](test_overlap_reference.py) of .000699. Average over common plane orientations as for the reference. The same permutation polynomial times the mean plane projector implements this average.

The binary check traces Y and 4AYA† down to **every triple and either consecutive four**. Each result is zero. The two offsets suffice forever by stationarity. The check uses integer entries with the weighted sum of term bounds below 2⁴⁰ before division and verifies exact integrality after division. The sign correlations on disjoint end links 1 and 4 also agree. Common rotation averaging preserves these equalities. Thus even joint sign histograms within each layer, and all undisturbed mean costs with arbitrary fixed contact weights, fail to distinguish the two preparations. Every triple has unchanged entropy. The full modular difference W₊−W₋ is **+.00052218** nats, resolved even with .00007 total error on the direct contrast. The tests compare the return decoder with an independent whole-register measurement.

### A held measurement that sees the difference

Record odd versus even exchange on 481–483 immediately before the first A. After ABA, immediately before B, record the sign on 290–481. Use the ideal two-projector measurement preserving each eigenspace. Keep all launches in the denominator. With Oᵢ the odd projector and U = ABA, the probability of two odd records changes by

    2 tr(Y O₃ U† O₂ U O₃)/200000 = −.000075.

The trace is exactly −15/2 in the plane and is unchanged by the common rotation average. This is a temporal correlation with measurement back action. On separate trials 481's single-colour match at count four changes by −.00013125. Both differences survive .00001 error per probability. The two-sign result identifies information a stress reader could use beyond undisturbed contact rates. Deriving a conserved stress from such records, including the intervention, remains open.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$p.nested_stress"
.venv/bin/python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$p.test_nested_stress"
~~~
