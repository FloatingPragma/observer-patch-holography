# What interaction remains when the charges can return in either order?

**The effective return to one charge order depends on frequency even at a fixed momentum transfer.** On the same pair of five-site apertures a momentum bin receives .011189 of all releases at π/2 and .000881 at π radians per sweep. A record of time spent in the other order gives .004514 at both settings. This effect requires coherent return through the other charged order. The local electric and exchange coefficients stay fixed.

[Port frequencies](pair_vertex_return.json) · [Forward simulation](pair_vertex_return.py) · [Forecast and checks](test_pair_vertex_return.py) · [Three calibration rates](pair_vertex.md#a-forecast-from-three-local-frequencies) · [Related elimination](../row_13/memory.md)

## One pair and two time comparisons

Keep the [two signed marks](pair_vertex.md#what-the-observers-compare) on the same twelve holders 14 through 76 with both exterior compensators. The Level 1 wiring comes from release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. Each sweep has three continuing counts including waits. The relative phase reference pays the common 13/108 per count, including the two exterior writes. This is a calibrated choice of frequency origin. A common shift of reference shifts the frequency axis.

The incoming colour occupies positions 2–6 and the lower positions 7–11, each uniformly in amplitude. Call this zero-pitch input x. The outlet receives every arrangement with the colour to the left of the lower. The other order continues on the guide. Within the two original apertures a spatial Fourier port f selects pitches k on the colour and −k on the lower, in radians per holder. These report opposite changes from zero in a finite register. All misses stay in the denominator. There is no spatial closing link.

For each attempt, prepare **one pair** in a superposition of M = 2,048 possible entry times. With z = exp(iω), time bin j = 0,…,M−1 supplies amplitude z⁻ʲ x/√M. At each sweep boundary route the outgoing left order into its own time bin. Admit that sweep's incoming left order on the next available input, leaving the right order undisturbed. Recombine the output bins with coefficients zʲ/√M. Number each output by the sweep producing it, starting at zero. Score the selected spatial mode on this temporal port. An unreturned pair also counts as a miss.

These are simulated trials. The lossless order sorter, control of entry and release, parked arms, matching of writes and coherent storage of time bins are supplied apparatus. The incoming bin replaces the **already extracted** order. No hidden history gets a fresh pair or an intermediate position observation. No record may distinguish paths later recombined. All guide visits go forward.

## Eliminating the other order

Use the same increasing position pair as coordinates in both orders. The squared electric field depends only on distance. All exchanges away from a meeting have identical amplitudes in both orders. At a meeting the two marks can swap. Consequently the entire sweep has the form

    U = [[A,B],[B,A]].

If the incoming and outgoing left amplitudes are x and Sx with common time dependence z⁻ʲ, the right amplitude y must satisfy y = z(Bx + Ay). Hence, with R = (I − zA)⁻¹,

    y = z R Bx,             S(z) = A + z B R B.

The second term is the delayed interaction in this projected experiment. It requires two order changes. At unit |z|, conservation of the full norm and identical incoming and outgoing right norms make S unitary. The computation checks ‖A²⁰⁴⁸‖ < .00038, so the inverse exists around the entire circle. A finite transfer from an empty guide measures

    S_M(z) = S(z) − z B R [I − (zA)ᴹ] R B / M.

Indeed the amplitude for a return after j extra sweeps is B Aʲ⁻¹ B at j ≥ 1. Of the M entry times, M−j allow that return. Sum with weights (1−j/M)zʲ and add A. This also gives a prediction without simulating a long time register.

**Two checks independent of the chosen momentum bin.** Differentiating S and using the unitary blocks yields

    −i S† ∂ω S = (R B)† R B.

The derivative matrix is positive and has rank eleven. Each of the eleven links can carry one order change in a sweep. A pair meeting on link l has one mark on each side. No earlier or later move in the same sweep can cross that cut again. Consequently the preimages of the eleven encounter inputs are orthogonal, as are the propagated swapped outputs. Each crossing has magnitude 1/√2. These are precisely the eleven nonzero singular values of B. The derivative thus cannot be a single phase delay shared by all 66 channels.

Averaging the derivative trace over a turn gives **66**. Expand R as a convergent power series and integrate the phases. The surviving traces tr[Aʲ B B† (A†)ʲ] telescope by B B† = I − A A†. This counts the hidden dimensions in the chosen comparison.

## A scale fixed by a free pair

The stationary equation z S(z)x = x is equivalent to z U(x,y) = (x,y), with y determined above. Thus we can select two comparison frequencies independently of the projected port by using the two lowest phases in [0,2π) of the unfiltered sweep. They are .09338162 and .11199040 radians per sweep on this reference. The first has y = x and the second y = −x. These phases are computed from the guide and could also be compared with a calibrated bypass on the corresponding prepared rays. Their separation is independent of the common phase. The ordering from the chosen cut is not an ordering of rest masses.

Use only the [local rates](pair_vertex.md#a-forecast-from-three-local-frequencies) to reconstruct g and τ in each matching, with diagonal τ times distance and exchange g(I−swap). The finite formula predicts all five measured bins at each of four temporal settings to within 10⁻⁸ in the calculation. The table gives the independent direct forward measurements, with no adjustment to any delay or spatial bin. The frequencies and apertures were explored on the known model.

| Temporal pitch ω | k = −2π/5 | k = −4π/5 | Unreturned after M |
|---|---:|---:|---:|
| .09338162 | .00672719 | .00124109 | .000050695 |
| .11199040 | .00585033 | .00115568 | .00004841 |
| π/2 | .01118909 | .00151233 | .00022673 |
| π | .00088109 | .00024723 | .00049004 |

**Controls.** Recording just the extra sweep count j before return eliminates interference between delays. The bin reads the sum of squared amplitudes with factors (1−j/M)² and becomes independent of ω. Separately, suppress only the colour–lower exchange at direct meetings, keeping every separate flight and electric term. Then B = 0 and the first bin reads .01573349 at all four frequencies. Thus a change of temporal pitch in the fixed apparatus alone cannot account for the contrast. Suppressing the exchange is an altered rule.

**Resolution.** The amplitude error from replacing S by the measured finite transfer is bounded by 1.00038 ‖f† B R‖ ‖R B x‖ / M. For k = −2π/5 this changes the probability by less than .00008 in all four settings on the calibrated model. For local calibration errors of 10⁻¹⁰ per input rate, the [one-count bound](pair_vertex.md#precision-and-scope) gives a generator error below 42.9 × 10⁻¹⁰ after removal of the common phase. Telescoping the norm changes over 3M visits bounds the finite probability discrepancy by .000027. Even .0001 additional total error per output frequency resolves the two −2π/5 comparisons in the table. These bounds require the stated timings, phases and routing. The receipt lists the five spatial bins in increasing Fourier index 0 to 4, then the five with the delay recorded, then the unreturned fraction. Divide by 10¹⁰.

This is a frequency-dependent effective interaction for an explicitly selected order. The complete two-order sweep needs no fitted frequency dependence. Changing the boundary at which an observer takes the pair out changes the effective comparison. No independently identified lightest charged species or intrinsic change of the electric coefficient follows.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.threshold_readout
.venv/bin/python -B -W error -m "$p.pair_vertex_return"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_pair_vertex_return"
~~~
