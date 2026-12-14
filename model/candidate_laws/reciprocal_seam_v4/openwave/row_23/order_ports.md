# Does the apparent change survive a measurement of every encounter?

**One contact gives a different exchange amplitude at each frequency. All eleven together recover the same amplitude, (1+i)/2.** A separate measurement of flights with both charge orders superposed predicts the return of a pair released in just one order. Deliberately disabling a neighbouring exchange leaves that flight calibration unchanged and breaks the prediction.

[Recorded comparisons](order_ports.json) · [Simulation](order_ports.py) · [Checks](test_order_ports.py) · [Original two-order return](../threshold_readout/pair_vertex_return.md) · [Electric control](../threshold_readout/pair_vertex_null.md)

## 2a · What the holders compare

Use the [same signed pair and writes](../threshold_readout/pair_vertex.md) on holders 14, 32, 35, 34, 73, 53, 55, 54, 57, 77, 79, 76. The simulated follow-up uses the Level 1 wiring of release `20261203-electric-seams-v1`, manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. Keep both compensators and deduct the common 13/108 per count on the phase reference. Every holder counts three continuing records per sweep including waits. The frequencies below are temporal phases per sweep on that reference.

Call the order with colour on the left visible, and the reverse hidden. Either order can be measured on fresh copies. In increasing position coordinates the sweep has blocks A for keeping order and B for reversing it. A coherent equal sum of orders travels by T = A+B without any order sorting. This gives a flight calibration on the same law including the electric writes.

Number the eleven links starting at zero. Each input port Vⱼ is prepared to put the two marks on link j just before its visit, using the adjoint of the preceding symmetric flight on the adjacent address pair. The output port is Wⱼ = T Vⱼ. These are specified preparations and analysers. The adjoint defines coefficients for preparation, with no reversed repair in the experiment. The common phase frame, coherent routing of addresses and writes, order sorter, delay storage and reference arms are supplied. The programme assumes accurate implementation of these ports.

Each sweep visits each link once. Before a particular meeting the marks must straddle its cut. After the meeting the marks still straddle it. A second meeting elsewhere in that sweep would put them on the same side. Thus distinct encounters have orthogonal input and output ports. At the meeting the electric prices coincide between orders. Symmetric exchange has unit amplitude, and the order-changing amplitude relative to that branch is β = (1−exp(−2ig))/2 with g = π/4. The entire sweep therefore satisfies

    V†V = W†W = I,     B = W D V†,     A = T − W D V†.

For native exchange D = βI. More generally each diagonal entry can specify a different encounter exchange while retaining all separate flights. This is the comparison class tested here. A single direct transition from visible V₁ to hidden W₁ calibrates β on 32–35.

## Two independently readable flights

Launch W and analyse V at stop n. First use the symmetric order without sorting, then on separate copies start hidden and remove the visible order after every sweep. Removed pairs count as misses. With z = exp(iω)/2, define

    G(z) = Σₙ zⁿ V†TⁿW,      K(z) = Σₙ zⁿ V†AⁿW,      n ≥ 0.

For each input and output choose n from 0 through 23 with probability proportional to 2⁻ⁿ. For amplitude h on that trial compare a matched bypass at relative factors q = 1 and −i. The signed frequency difference of the two ports is (|1+qh|²−|1−qh|²)/4. Include exp(iωn) on the trial arm. The two differences recover both quadratures, averaged over stops. Multiply by the sum of the stop weights to obtain the truncated matrix. The same quadratures at one sweep give the direct β. The receipt gives differences in units of 10⁻¹⁰, real then imaginary, output rows and input columns. Pitches are in quarter turns.

The resolvent identity applied to A gives

    K = G − z G D K,      (K⁻¹ − G⁻¹)/z = D

where both inverses exist and z ≠ 0. The first identity also works without inverting either flight. Thus eliminating the reverse order gives a frequency-dependent return, while comparing its inverse with the symmetric flight removes the entire propagation contribution on these ports. Inverting one matrix entry instead loses paths through the other encounters.

## A held prediction on 32–35

Launch visible V₁ once. On each of the next 25 sweeps extract the visible order, store the W₁ component and let the hidden order continue. Combine the bins with weights 1,z,…,z²⁴ divided by their Euclidean norm L. Score the selected output per original launch. No path may leave a record of which delay contributed. The first amplitude is 1−β. The bin after n additional hidden flights and two crossings has amplitude β²(V†AⁿW)₁₁. The prediction uses **only the symmetric flight and the one direct crossing**, leaving the entire hidden-flight tape and the coherent return out of calibration.

    Kpred = (I + z β G)⁻¹ G
    Ppred = |1 − β + z β² (Kpred)₁₁|² / L²

| ω | Apparent (1/K₁₁ − 1/G₁₁)/z | Prediction using G₁₁ alone | Full prediction | Measured | Changed 14–32 |
|---|---|---:|---:|---:|---:|
| 0 | .335 + .269i | .482835 | .493560 | .493560 | .485537 |
| π/2 | .674 + .682i | .302906 | .311363 | .311363 | .300145 |
| π | .457 + .650i | .308775 | .308546 | .308546 | .306364 |

Full predictions miss by less than 3 × 10⁻⁹ numerically. Even the smallest miss with G₁₁ alone exceeds .00022. In the altered-rule control only the exchange between the two marks meeting on 14–32 is suppressed. The symmetric flight and the direct 32–35 reading remain identical. The held rates move by more than .002 at every pitch. Independently, the full inverse identifies D₀₀ = 0 with all other entries unchanged. The operator error in D on either tape is below 1.3 × 10⁻⁶ in the replay.

## Resolution and scope

With absolute error 10⁻⁸ per signed difference including rounding, each matrix has operator error at most η = 22√2 × 10⁻⁸ + 2⁻²³ from readout and the omitted tail. The recorded minimum singular values exceed .233. Both exact and perturbed inverses have norm below 1/.23. The inferred D then costs at most 4η/.23² < .000033.

For the native forecast, ‖K‖ ≤ 2 and (I+zβG)⁻¹ = I−zβK has norm below 1.71, or 1.72 after perturbation. Differencing the two solves bounds the K error by 1.72·1.71η + |z|·2.01·2√2 × 10⁻⁸, below 1.31 × 10⁻⁶. Including the finite return tail gives amplitude error below 5 × 10⁻⁷ and probability error below .000002. Even .00005 additional held-rate error resolves the single-port discrepancy. These are required tolerances for the specified apparatus.

This isolates an effective encounter response with a measured intermediate channel. The reduced return is useful for predicting a selected order. Its dependence on frequency does not identify running of the electric strength or a threshold set by the lightest charged excitation. A different source of running would need its own discriminator. No grade changes.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_23
.venv/bin/python -B -W error -m "$m.order_ports"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_order_ports"
~~~
