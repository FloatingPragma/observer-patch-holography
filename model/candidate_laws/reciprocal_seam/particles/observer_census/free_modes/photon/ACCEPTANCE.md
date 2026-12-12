# Would the receiver miss a different wave?

**At one appointment, yes. Combining two appointments covers every one-quantum direction in the 103-loop source component.** The simulated receiver now gives at least **91.05%** probability of exactly one quantum in the predicted packet with the other monitored modes empty, on trials selected by the sender's dark sign. The [single appointment bound](MATCHED.md) for that packet was 83.74%. The joint confidence level is at least 99% for simulated sampling noise.

This tests the detector's sensitivity to other incoming patterns. It does not show that the source can excite a second polarization or that the finite camera transmits two polarizations equally. A single prepared polarization would also give a null in an analyzer set to reject it. The photon rating stays 3/5 and OW-29 stays Partial.

[Design and calibration correction](ACCEPTANCE_DESIGN.md) · [Simulation](acceptance.py) · [All settings and counts](acceptance.json) · [Independent calculation](verify_acceptance.py)

## Which observers compare what?

Use release `20261203-electric-seams-v1`, Level 202 radius 7,904, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. Observer 1557806150 sends the same two coherent directions around face 67. The receiver at 1557806168 and its partners use the [100 accessible loops](MATCHED.md) reached without crossing the source rim or the three balancing stations. They use fresh copies at each setting. Each endpoint counts its own free comparisons after release on the declared schedule. Nobody measures a physical travel speed here.

For each test, choose two loops. Combine their signal amplitudes with opposite calibrated weights so the predicted one-quantum packet cancels. Record the selected receiver port together with a return to the calibrated vacuum. Later compare this joint event with the source sign. A joint event after cancellation can reveal an unexpected wave. Each terminal instrument uses the same one- and two-winding displacements as the count experiment on just two rims, with coherent route control. Its vacuum check still covers the whole monitored field, including the source region. The 100-loop coherent count is needed for the separate positive lower bound.

* At comparison 13 compare each of the other 99 accessible loops against 75. Within the space orthogonal to the predicted packet three independent patterns are invisible to all these tests.
* At comparison 49 compare 146, 69 and 142 separately against 141. These three settings resolve all three missing directions. No phase comparison between different trials is required. The inference assumes identical source preparation and the calibrated free evolution between appointments.

The choices followed a numerical search on the predicted responses before drawing counts. No timing or detector setting was selected from the count results.

## Counts and controls

Each row uses 16,777,216 simulated trials at **each** of 102 settings. Values are sums of joint counts across settings. A trial is used only once.

| Input or control | Coincidences |
|---|---:|
| Selected two-direction source | 0 |
| Exactly one in the target packet | 0 |
| Least visible orthogonal one-quantum pattern | 24,461 |
| Least visible pattern in the early blind space | 44,218 |
| Selected packet advanced by one extra free comparison | 1,023 |
| Receiver keeps a record of which rim it used | 116,667 |

All 44,218 counts of the early blind control come from the last three settings. The difficult one-quantum controls are mathematical inputs to the detector. No booked preparation of them is claimed. The offset and retained label show that the null needs both timing and coherence. The experiment does not turn archive readings into physical quantum detections.

## Why the null has a uniform interpretation

Let f be the normalized predicted one-quantum packet at comparison 13. In its coordinates the receiver rows are uᵢ† at 13 and uᵢ†U³⁶ at 49 for the [positive-frequency free step](DELAY_PAIR.md) U. Stack them as Y. Write h = Yf. Each row of M takes a signal i minus hᵢ/hⱼ times its reference j, divided by the sum of absolute controller weights including the winding factors. The one-quantum analyzer D = MY annihilates f. The 102-dimensional orthogonal complement needs at least 102 scalar complex amplitude settings to have no blind direction. This panel attains that minimum for this class of linear analyzers.

The minimum singular value on that complement is 0.03818545. Restricted to the three early blind directions the late panel gives 0.05113050. An independent calculation using a matrix square root in face coordinates and explicit coherent branches confirms both. The first exploratory estimate used the second smallest singular value. We corrected the calibration before sampling and used the lower value 0.038. The estimated target amplitude norm is below 10⁻¹⁰.

The [winding cancellation](MATCHED.md) removes even and three-quantum terms. To include coherent leakage from all higher occupations, set G = YY†. The Gram matrix for the remaining higher-occupation rows is

    M [ (16/9) sinh(G) − (4/9) sinh(2G) + sinh(4G)/36 − G ] M†,

with entrywise functions. This follows by summing the squared winding coefficients (4/3 − 2ⁿ/6)² times G raised entrywise to n and divided by n! over odd n above one. Its largest eigenvalue is 1.57110 × 10⁻⁷ rounded up. Use 2 × 10⁻⁷. These are numerical calibration checks, conditional on the transfer matrices and detector model.

Let S be the sum of the 102 joint probabilities. With independent trials at each setting the probability of all zeros is at most exp(−NS), where N = 2²⁴. Thus S ≤ −log(0.009)/N = 2.80770 × 10⁻⁷ rounded up at error probability 0.009. For an arbitrary mixed input, purify it and stack the success amplitudes for all settings. The reverse triangle inequality gives, for the weight p of exactly one quantum in the orthogonal complement inside this component,

    0.038 √p ≤ √S + √(2 × 10⁻⁷) + 10⁻¹⁰.

In particular **p < 0.000662**. No assumption that all inputs occupy f enters this implication. The other 85 disconnected loops are outside this coverage statement. Their excitation cannot give a joint vacuum event through these displacements.

For the positive count, use only the selected lower endpoint of the [previous matched detector](MATCHED.md). Its error probability is 0.01/14. Its one-quantum success vector lies entirely in the source component. Thus its 91.12% bound holds for exactly one quantum *in that component* with all other monitored modes empty. Higher occupations already enter its tail bound. Subtracting the orthogonal upper limit gives **more than 91.05% in f alone**. The two error probabilities sum to less than 0.01. This combines two instruments on identically prepared selected ensembles. It does not multiply confidence levels.

The remaining question is how the source, propagation path and observer comparison select a physical direction. The test closes a detector blind spot on the specified opening. It cannot recover a polarization removed before the receiver, assign physical momentum to a mode, or exclude a quantized scalar field.

## Reproduce

In the [camera environment](QUANTUM.md#joint-simulation-and-verification), run `python3 -B acceptance.py` and `python3 -B verify_acceptance.py`. Run `python3 -B verify_matched.py` for the original positive-count calibration.
