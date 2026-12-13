# When does a charge cross the step?

**The probability of reaching the last 70 holders stays below .0031 at every complete sweep for the slower pulse at winding three. A faster pulse reaches them with probability .46307 at sweep 80.** The edge follows from the measured inertia and a constant electric price. Together with the opposite-end triple and a calibrated exchange angle, four local charge frequencies recover the relative phase even where the distant signal nearly vanishes.

[Calculation](edge.py) · [Readings](edge.json) · [Checks](test_edge.py) · [Charge calibration](../rest_reference/refraction.md) · [Live cut](../rest_reference/step.md) · [OW-23](../row_23/README.md)

## Change the incident wave or the electric setting

Use the [200-holder preparation](../rest_reference/step.md#which-reports-are-compared) on release `20261203-electric-seams-v1`, Level 4, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. These are simulated follow-ups on the archived contacts. The same lower among colours, held exterior and single integer circulation u give a step between 4927 and 4925. The pulse starts wholly on the left. After 400 local counts including waits, record the chance that the lower is at any of positions 130–199, from 1324 through 175. Include all trials. This is a location at a stop. An earlier crossing followed by return need not register.

One separate comparison at u = 1 [measures](../rest_reference/refraction.md#a-held-prediction-and-an-independent-clock-check) g = .78539816 and the price increment f = .07407407 per count. The balanced inertial coefficient M = 2 cot g also follows from three sharp frequencies. Put h = Arg exp(5iuf) in (−π,π]. On the tested branch 0 < h < 2g, the balanced phase θ(k) = 2g − 2 asin(sin g cos k) meets the right minimum at

    k* = acos[sin(g − h/2) / sin g].

Below this wave number the right-hand continuation decays. Above it the continuation oscillates. A finite packet has a range of wave numbers and can reflect at the joining contact. To predict the stop probabilities use the measured g and uf in the full five-count step, retaining the joint contact rotation even where h folds. The release uses the same programmed inputs in the native visits.

| Incident phase per link | u | Edge k* | Predicted and observed far probability |
|---:|---:|---:|---:|
| .81 | 1 | .64554 | .20791439 |
| .81 | 2 | .96401 | .00003027 |
| .81 | 3 | 1.24275 | .00000253 |
| 1.40 | 3 | 1.24275 | .46307208 |
| .81 | 17 | .11475 | .73239399 |

The 1.40 input was held out of calibration. The other settings reuse the [pulse records](../rest_reference/step.json). The comparison checks consequences of a known model. Ideal probabilities agree within 10⁻¹¹. For fixed input, errors in g and f contribute at most 400(2|δg| + |u δf|) to the probability error by telescoping the steps. The one-winding local bounds for 10⁻⁶ errors on its ports give less than .0061 at u = 3. This resolves the difference between pulses. The following bound addresses small transmission without propagating errors for 400 counts.

## Why the whole right profile can be read near the cut

For a stationary line of sweep phase θ, measure relative to the common left price. On the right put φ = θ − h, z = exp(−iφ/2), y = sin(g − φ/2)/sin g. Number right sites j from the outer endpoint inwards. Let Aⱼ be the amplitude at j just before contact with j−1, following successive contacts inward through as many sweeps as needed. A₀ is the endpoint before its visit. Remove the common right phase count by count. At every contact of the line, the probability on either side of that edge must be unchanged because only that visit can change it during a sweep. Thus Pⱼ = |Aⱼ|² is read at any stop.

The balanced stay and hop amplitudes are r = exp(−ig) cos g and t = i exp(−ig) sin g. After the visit with j−1, the amplitude Bⱼ at j obeys r Bⱼ = t z² Aⱼ₋₁ + (r²−t²) Aⱼ by eliminating the input of its neighbour. At the next visit z² Aⱼ = r Bⱼ + t Aⱼ₊₁. With the [endpoint relation](../rest_reference/refraction.md#why-three-readings-determine-the-curvature) this gives

    A₁ = (2yz − 1) A₀,     Aⱼ₊₁ = 2yz Aⱼ − z² Aⱼ₋₁.

The last amplitude reached this way is the holder beside the live cut. The recurrence needs only the balanced contacts on the wing. Dividing by zʲ gives roots with sum 2y and product one. Squaring magnitudes gives a constant and the two squared-root powers. Therefore consecutive first differences D of P satisfy D₁ + D₃ = (4y² − 2) D₂ in either orientation, also by continuity at a repeated root.

On separate stationary preparations use just 4925, 4922, 4901 and 4909 to obtain y² = 1/2 + (D₁ + D₃)/(4D₂). Require a resolved D₂. At the opposite end use [the three sharp readings](../rest_reference/refraction.md#why-three-readings-determine-the-curvature) to obtain x = cos k > 0. Use the broad domain 0 < h < 1.4 and .78 < g < .79. Then 0 < asin(sin g x) + h/2 < π/2 fixes the positive root y, even when y > 1. Infer

    h = 2 [asin(sin g y) − asin(sin g x)],     χ = (h + 2πn)/(5 · 8 · u).

Here n = 0 at u = 3 from the independent single-visit calibration at u = 1 and the assumed linear change with winding. This chooses the branch, leaving the within-branch value to be inferred. Without that calibration the line comparison allows other whole turns.

| Stationary line at u = 3 | y | Far probability | Inferred 108χ |
|---|---:|---:|---:|
| 39 | 1.01108 | .000004945 | .99869 to 1.00131 |
| 45 | .98915 | .47506734 | .99745 to 1.00255 |

The two y intervals stay on opposite sides of one. The intervals allow 10⁻⁶ absolute error per sharp frequency and per independent calibration port. These line launches are supplied as in the [refraction comparison](../rest_reference/refraction.md#precision-and-scope). Their occupancies are distinct from the left-launched packet readings. Both return χ = 1/108 in ideal arithmetic.

## A finite bound for every complete sweep

**First bound each slow line.** At u = 3 the six one-winding sharp frequencies with errors 10⁻⁶ imply .78 < g < .79 and 1.10 < h < 1.13 using the electric square. For θ in [.08,1.02], sin(g − φ/2)/sin g ≥ sin(.79 + .04)/sin(.79) > cosh(.277). Write y = cosh κ. Solving the recurrence yields

    Pⱼ/P₀ = [cosh((j+1/2)κ)/cosh(κ/2)]²
           + 2(1 − cos(φ/2)) sinh(jκ) sinh((j+1)κ)/sinh²κ.

If P₀ vanishes the whole wing vanishes. Both terms are nonnegative. Over d inward steps the cosh factor grows by at least exp(dκ)/2 and each sinh by at least exp(dκ). Thus Pⱼ ≤ 4 exp(−2dκ) P(j+d). Sum over j = 0,…,69 with d = 30. Each normalized line puts at most 4 exp(−60 · .277) < 2.422 × 10⁻⁷ on the far holders.

**Then bound all other lines together.** Use the .81 pulse, supported on 11–84. Its earliest possible visit to the cut is sweep 10. In the reversed order the first possible visit from the same support is sweep 7. A path back to the support that touches the cut therefore needs at least 10 + 7 − 1 = 16 sweeps. Through delay 15 the [initial left interference ports](../rest_reference/step.md#a-kinetic-comparison-made-only-at-the-stops) with the cut idle give exactly the full sweep return moments. The two port probabilities aₘ,bₘ give the moment (2aₘ−1) + i(2bₘ−1) of exp(−imθ). This uses a coherent parking comparison on separate copies. No intermediate record marks the travelling pulse.

For w = θ − .55 reduced to [−π,π], use

    F(w) = |(1 + exp(iw) + … + exp(5iw))/6|²,
    Q(w) = [2(1 − F(w))]³.

Q is nonnegative with degree 15. For |w| ≥ .47 it is at least one. Indeed F falls on [0,π/3] since x cot x decreases on (0,π), and F(.47) < .5. From π/3 to π the geometric sum gives F ≤ 1/9. The mean of Q from the fifteen moments is .00207248. Each pair of port errors ε changes a moment by at most 2√2 ε. The sum of the absolute nonconstant coefficients is below 8.319. Directed interval arithmetic at ε = 10⁻⁵ gives total weight outside the slow interval below .002308.

Every complete sweep preserves these weights. The projected amplitude norm from the slow interval is at most the square root of 200 times the single-line probability bound by Cauchy–Schwarz. The remaining projected norm is at most √.002308. Adding the norms before squaring gives **less than .0031** for every full sweep. This assumes the stated launch support, time-independent cycle and detector calibration. There is no inference about the maximum along a continuously monitored trajectory.

**For [OW-23](../row_23/README.md)** the apparent onset moves with the applied step and even returns after phase folding. The local price agrees across this edge. An intrinsic change of interaction tied to an independently identified charged scale remains open. This test concerns one static electric response on a prepared path. Other couplings, memory and responses involving more than one mobile charge require their own comparisons.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.threshold_readout
.venv/bin/python -B -W error -m "$p.edge"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_edge"
~~~
