# Which part of the pair return needs electric motion?

**Pure exchange already produces a frequency-dependent return.** Changing the electric writes changes that dependence. Two one-charge measurements and an exchange calibration predict both complete transfers. The test isolates an electric contribution and bounds what can be inferred about an additional scale-dependent interaction.

[Rates](pair_vertex_null.json) · [Simulation](pair_vertex_null.py) · [Replay and forecasts](test_pair_vertex_null.py) · [Two-order protocol](pair_vertex_return.md)

## Keep every exchange and hold the field fixed

Use the same twelve holders, three counts per sweep, coherent temporal ports and order sorter as in the [charged trial](pair_vertex_return.md). Replace vacancies by colour 1 and use colours 2 and 3 as the two marks. All twelve charges are +1 in thirds. Hold four lowers at 0–3. The receipt lists the fixed exterior writes as source, destination, signed amount. Every enrolled electric write stays zero. The reference pays the fixed exterior cost in each trial and the common 11/108 internal baseline in the charged trial. The two preparations have identical exchange permutations and priorities throughout the 132 arrangements. The colour comparison requires a supplied common frame.

On the −2π/5 spatial port the frequencies per attempt are

| Temporal phase | Pure exchange | Charged pair |
|---|---:|---:|
| .09338162 | .00516723 | .00672719 |
| .11199040 | .00566306 | .00585033 |
| π/2 | .00484028 | .01118909 |
| π | .00028147 | .00088109 |

At the first two settings even the direction reverses. The change between the last two settings differs by .00575. This uses the stated reference in each experiment.

## A check independent of the spatial port and frequency origin

Choose uniformly among the 66 sharp ordered inputs and compare one sweep with a coherent bypass carrying identical stock and writes at launch. With relative multipliers 1 and −i on the sweep, the bright frequencies are (1 + Re t)/2 and (1 + Im t)/2 where t = tr A/66 in the [order block notation](pair_vertex_return.md#eliminating-the-other-order). Sum over all terminal addresses without conditioning on success. The measured |t| falls from .26939249 to .26192284. This survives a common phase per sweep within either trial.

In fact |t| is the magnitude of the first Fourier coefficient of the normalized trace of the stationary delay matrix. With z = exp(iω), R = (I − zA)⁻¹, expand tr[(RB)† RB]/66. The coefficient of z is

    tr[ A Σⱼ Aʲ BB† (A†)ʲ ] / 66 = tr A / 66.

Here BB† = I − AA†. The sum telescopes and both trials have ‖A²⁰⁴⁸‖ < .00038, bounding the first 2,048 terms' truncation error by .00038². The bypass measures the exact harmonic under this model without scanning frequencies. The trace removes the chosen spatial channel. The sorter and sweep convention still specify the comparison.

## Predict the charged run without a pair calibration

First read the one-count swap probability .5 between the two colours on 35–34 to infer g = π/4 on the short branch 0 < g < π/2. Next release just one lower at 35 among vacancies. Keep the [two held colours](pair_vertex.md) and add a third feeding either 58→76 (f = 1) or 17→14 (f = 2). For position j starting at zero the internal squared writes sum to

    E_f(j) = j f² + (11−j)(f−3)².

After one count measure the transfer probability p to 34 and, on separate copies, the antisymmetric probability o across the two addresses with writes restored. Conservation of the active generator gives Δ p + 2go = g for the rightward price increment Δ. The two p values are .49996645. The odd frequencies .50884135 and .49115865 recover increments −1/36 and +1/36.

For the signed pair at ordered positions a < b, either label order gives squared sum 11 + 3(b−a). Exactly

    E₁(a) + E₂(b) = 55 + 3(b−a).

Subtract the constant parts. The two calibrated gradients therefore act on the **left and right ranks**, including through every order change. Together with the measured exchange and the registered matching schedule they determine each active generator, hence every sweep and return. This retains a two-body constraint. At a crossing the assignments change labels. Independent tagged particles would give a different prediction.

Using half the difference of the measured slopes and no pair output, the tests reproduce all recorded frequencies within 10⁻⁸ numerically. With errors ε = 10⁻¹⁰ per calibration frequency the [local bound](pair_vertex.md#precision-and-scope) costs 1.1ε on g and 3.3ε per slope. The probability error through 6,144 counts is below .000027. An additional .0001 per terminal frequency still resolves the four-rate contrast. Each measured |t| costs at most 2√2 times its quadrature error. These are conditional tolerances with matched phases, timings, sorting and exchange rules. Divide receipt counts by 10¹⁰. The local entries give swap then p,o for each feed. Quadratures list pure then charged. Pure rows follow the charged receipt format.

The reference-independent difference establishes sensitivity to electricity. The finite effective return depends on which order continues. No residual change of electric strength is needed after rank propagation and encounters. Neither a physical onset tied to the lightest charge nor a coupling transferable beyond this comparison follows.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.threshold_readout
.venv/bin/python -B -W error -m "$p.pair_vertex_null"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_pair_vertex_null"
~~~
