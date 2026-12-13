# Which whole turns does one sweep hide?

**Four shorter delays select an additive sweep generator on the two isolated fragments, given a phase reference and a price window.** Two independent ways of reading the phases and a third using the visit costs select the same branches for all 120 stationary inputs on each half. Relative clock alignment matters. A locked joint comparison selects the additive answer on **4,827 of 14,400** mode pairs at the nominal calibration. Giving equal weight to four relative starting counts recovers all 14,400. These readings do not identify a rest mass.

[Simulation](count_energy.py) · [Per-mode port rates](count_energy.json) · [Checks](test_count_energy.py) · [Joined control](clock_alias.md) · [Isolated duration test](fragment_branch.md)

## A clock comparison on each side

Use the [two halves](../row_13/fragment_meter.md#a-separate-reference-for-the-cost-of-two-fragments) of the 1557806156 to 1557806862 guide, with the link 5 exchange suppressed and the fourth electric exposure retained. These simulated follow-ups use Level 202, radius 7,904, release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. Keep the zero exterior, parked faces, alternating colour signs and all four continuing records, including waits. Each half has its own clock.

Prepare each stationary ray v of the four-visit return V separately. This is a supplied calibration. Two balanced bypass measurements recover z = ⟨v|Vv⟩, from plus frequencies (1 + Re z)/2 and (1 + Im z)/2. Sort q = −arg z modulo 2π in [0,2π). Adjacent phases differ by over .00068 radians in the simulation. Write vₜ for the input advanced by t visits, so v₄ = exp(−iq)v₀. On fresh copies compare four delays t = 0,1,2,3 with phases set using that ray's q. Recombine with no surviving record of which delay occurred. The four frequencies are

    wₙ = ‖Σₜ exp(i(q + 2πn)t/4) vₜ / 4‖²,   n = 0,1,2,3.

These are calibrated coherent delay arms. A classical log of distinct alternatives makes all four results 1/4. Unknown reference phases or residual writes can invalidate this measurement.

A second instrument samples one adjacent comparison uniformly, using just a single additional visit and a matched bypass. The two quadratures give

    a = Σₜ ⟨vₜ|vₜ₊₁⟩ / 4 = Σₙ wₙ exp(−i(q + 2πn)/4).

The equality follows by summing the four roots of unity, including the wrap from 3 to 4. Maximizing Re[exp(ik/4)a] for k = q + 2πn minimizes the mean squared error in representing one actual count by a phase alone.

On each half the largest w wins by over .116 and the adjacent comparison by over .192. Both select n = 0 for 85 rays and n = 1 for 35. A third reading, the sum of the four local contact means on the actually visited inputs, lies within .667 radians of that k in every case. It therefore selects the same nearest turn. The differences from k need not vanish.

## What action follows?

Take K with these k on the calibrated local rays. Then exp(−iK) = V. The finite action with L = i(ψ†ψ̇ − ψ̇†ψ)/2 − ψ†Kψ generates the measured sweep at integer sweep times. Between sweeps the contact sequence is still needed to predict individual comparisons. The intermediate continuous interpolation is a choice.

The selected values range from 1.48538 to 8.48466 radians per sweep. Integer count delays cannot distinguish k from k + 8πm. We use [0,10] as the local branch window, motivated by the [bound on the visit price](../row_13/fragment_meter.md#one-more-actual-sweep). That bound applies to the visit price. Requiring the generator to share this window is an additional convention. An unknown common reference frequency also affects absolute readings.

## Two local clocks

On a stationary product, try reading both halves together. Start the right input ahead by r visits, retaining the advanced ray and its phase, or use the corresponding shifted preparation. Each arm advances both by t counts. Use their calibrated sum k₁ + k₂ for the phase ramp of port zero. In this convention the two corrected histories repeat after four counts. Their product is a function of t and t+r.

Averaging **probabilities** over r = 0,1,2,3 cancels cross terms between distinct right harmonics. The four port frequencies become the circular convolution of the two local distributions after relabelling each winner as zero. Port zero then wins on every pair by over .01048. The corresponding adjacent test factorizes and wins by over .0202. This checks additivity on identified mode pairs. A degenerate joint phase alone cannot prepare those individual modes.

At r = 0 the pair with zero-based indices (37,37) gives .81078 at port one. At r = 3 it gives .71213 at port zero. For each challenger let dᵣ be port zero minus its rate. A change of total variation δ in the four origin weights can reduce the mean contrast by at most δ(max d − min d). Checking all 43,200 contrasts in the simulated calibration gives a worst threshold between .00755054 and .00755055. Shifting .00756 of the weight from 3 to 0 reverses the example. This narrow boundary uses the computed rates. Equal numbers of trials at each offset avoid reliance on a random clock distribution. No universal clock is assumed.

The receipt rounds to 10⁻⁸. With total errors up to 10⁻⁶ per binary or delay frequency, local phase errors stay below .000003 radians, including the two quadratures. Each convolution term changes by at most 2.000001 × 10⁻⁶, so the uniform-origin gap remains above .0104. For the locked comparison two near ties could change the count, leaving 4,825 to 4,827 matches. This tolerance covers the port settings, phase ramp and readout together. The fine bias threshold above is a simulation sensitivity test.

## Can both prices transfer to the joined guide?

On the two [successful splits at count 20](fragment_branch.md#can-at-least-the-two-means-agree), measure the sum K₁ + K₂ in the product analyser. The minus and plus preparations succeed about 423 and 377 times per million, respectively. Conditional mean prices are **10.14533 and 10.99911** radians per sweep. For the stationary duration price the corresponding means are 10.22033 and 10.93490.

Even allowing .0015 error on each new conditional mean, their contrast exceeds .8507. The rare-split test separately requires 10⁻¹¹ total error per joint rate and one common bypass phase for the two inputs at each delay. The [finite interval test](test_fragment_branch.py) with the same intact return records at delays 1 through 20 gives a contrast below .8500 for every joined generator of occupied width at most **2π + .47**. A shared additive offset cancels. Thus such a generator cannot reproduce both isolated prices. A wider spectrum is possible. These prices weigh the supplied isolated halves with all their contents. Assigning them to the two individual nines, identifying a rest frame and setting physical units remain open.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_15
.venv/bin/python -B -W error -m "$p.count_energy"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_count_energy"
~~~
