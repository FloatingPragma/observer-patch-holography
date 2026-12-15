# Does the mutual price follow the measured momentum transfer?

**One probe gives a freely moving lower a pitch change of 1/9 radian per cell. This one reading predicts the full two-probe comparison at five timings and two incoming pitches.** The two internal responses split by different amounts even at identical transfer. Their common price per shared link and exposure stays at 1/54 radian. A small additional joint price changes no pitch, yet the same instrument detects it.

[Terminal records](momentum_price.json) · [Bookings and release](momentum_price.py) · [Independent forecast](test_momentum_price.py) · [One live contact](mutual_price.md) · [Motion calibration and limitations](cell_kick.md)

## 2a · Measure the impulse and the joint price separately

Use the [five cells](../row_30/README.md#the-comparison) of Level 4 on release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. The wiring is deposited. This calculated follow-up supplies fresh stocks and exterior, coherent preparations and transpositions, matched dwell intervals and terminal analysers.

    (1207,1204) (1192,1236) (1239,1238) (1244,1247) (1245,1237)

Use one lower among vacancies, with the f=−1 alternating cuts. Start a positive colour at 1205 and another at 1206. Each can move through the entire displayed path and holder 1270, the first to 1271 and the second to 1276. These paths have **L=10 common links**, including 1237–1270. Colour at holder 1 balances the charge. The [receipt](momentum_price.json) gives all initial cuts with the lower at 1192, and the fixed exterior. The calculation checks reciprocal enrolment and the outward sum at each placement.

* Every holder counts three continuing records from the aligned release, including waits. The lower moves freely for A,B,A with A within cells and B between them. Both charge writes and every tree price stay live. Probe colours are held at their chosen endpoints during each visit.
* Bits 00,10,01,11 select which probes move. A separate three-bit mask specifies **when** they are away. For example 010 moves the selected probes just for B. At a boundary, transpose a probe's two endpoints using booked whole exchanges along the path and back, restoring all intermediate labels. Return both probes before analysis. The bookings are supplied between release visits. The comparison excludes their duration and assumes calibrated or cancelled booking phases.
* Launch equal weight on the five cells with neighbouring amplitude ratio −exp(ik) and the same unit two-component column r within each. Use k=−1/6 and .3. Interfere the central cell with its right neighbour as in the [signed fringe experiment](cell_kick.md). With columns a,b, read ‖a−b‖²/2 and ‖a+i b‖²/2. Multiply by five and subtract one for cosine and sine. This measures pitch at launch and reception on fresh copies with r=(1,0).
* For each moved alternative j interfere it against 00 on a balanced path. Record the bright frequency at the central cell, summing over both holders 1239 and 1238. Apply phase 1 or −i to j. Use the two basis columns and the normalized sums (1,1) and (1,i). Every miss counts. Separate detections without the interferometer give central and neighbouring pass rates 1/5 on each of these inputs in each alternative.

With coherent recombination of all transported writes and no surviving path record, the last check establishes that the central output is Mⱼr/√5 with Mⱼ unitary on this two-dimensional input. Each pair of bright frequencies, multiplied by ten and reduced by one, gives the real and imaginary parts of r†Zⱼr for Zⱼ=M₀₀†Mⱼ. Four columns determine Zⱼ by polarization. Compare

    K = Z₁₁ Z₁₀† Z₀₁†,          Φ = −arg det(K)/2.

The common phase Φ is defined modulo π. The two eigenvalues on the short branch are exp(−iΦ ± iγ). Independent scalar probe phases cancel. A common unitary analyser change cancels and a common input basis change conjugates K. A joint phase error can imitate a mutual price. The receipt lists arms 00,10,01,11 in that order, omitting 00 for bright frequencies, and scales probabilities by 10¹².

| Away mask | Joint pitch change | Φ | γ at −1/6 | γ at .3 |
|---|---:|---:|---:|---:|
| 100 | 2/9 | .18518519 | .00260405 | .00292593 |
| 010 | 2/9 | .18518519 | .00160701 | .00160701 |
| 001 | 2/9 | .18518519 | .00035696 | .00035696 |
| 110 | 4/9 | .37037037 | .00840602 | .00879725 |
| 111 | 6/9 | .55555556 | .01462855 | .01484997 |

## 1 · Why a single transfer predicts both responses

Use the [registered electric square](../../SPEC.md#the-local-comparison) with coefficient χ and the independently selected short neutral turn g=π/4. When j probes are away, every common cut decreases by j. Moving the lower right across a cut increases that cut by three. Thus adjacent price increments within and between cells are

    l = (1−2j)s/4,     b = (−1−2j)s/4,     d = l+b = −js,     s=12χ.

The cell-to-cell increment d adds a scalar to the generator on translating any active pair. The pitch after that visit is k−d. At three visits all dependencies for the two sampled cells lie in the array. **Use only the first launch and the single-probe 100 fringe** to infer s from the pitch change. The remaining angles use this measured s, including both joint and single displacements.

Let W be the electric price with the lower at 1239 at the chosen placement. Remove the scalar phase exp[−i(W+l/2+g)] per visit. Define

    R(x) = exp(−i [[−x/2,−g],[−g,x/2]]).
    A uses R(l).
    For B write R(b)=[[u,v],[w,y]], h=−exp(ik) at entry to B.
    B uses diag(exp(id/2),exp(−id/2)) [[y,w/h],[hv,u]].

At B the two entries of the central cell belong to different pairs. Their mean prices relative to the removed scalar are −d/2 and +d/2. The incident neighbouring entries bring factors 1/h and h. These formulas give determinant one at each visit. No measured final matrix is needed in this forecast.

The mixed difference of W is 2χL on an away visit, directly from (E−2)²−2(E−1)²+E²=2. The term l is linear in j. For m away visits the common price is therefore Φ=Lms/6. If V₀,V₁,V₂ are the products of the displayed reduced matrices for zero, one and two probes selected, the full prediction is

    K = exp(−iΦ) V₀† V₂ (V₁† V₀)².

The largest entry error on rounded frequencies is below 2×10⁻¹⁰. Add .002 to the price at 1237–1270 only when its reading is −4. This changed-price control adds .002m to Φ and leaves the isolated probes, all lower pitches, cell probabilities and γ unchanged. Thus observing the impulse alone would miss a genuine difference in the mutual price.

## Resolution and scope

Allow ε=10⁻⁸ per raw rate, with exact preparation, geometry of the bookings, neutral angle, central unitarity and the indicated branches. The pitch error is at most asin(5√2 ε)<8ε. Each diagonal entry of Z costs at most 10√2 ε, an off-diagonal at most four times that, hence less than 83ε in Frobenius norm. The product error is below 250ε. Its determinant half-angle costs at most asin(250ε), since each eigenvalue after multiplying by the exact inverse is within 250ε of one. Each predicted A costs at most 10ε in operator norm by the centred generator error. B costs at most 66ε including the two incoming pitch and diagonal phases. The six reduced products and common phase cost at most 6·86ε+80ε in total. Even combined with readout this is below .000009. These are design tolerances on simulated rates.

The changing γ is a coherent response of the **mobile lower** at fixed electric price. The first three rows rule out interpreting that response as a function of transferred pitch alone. The phase average supplies a separate test of the joint price. This goes beyond a prescribed circulation by moving two actual charges. Their routing remains booked. A cell fringe gives momentum modulo a turn in a supplied translation convention. There is no absolute length, independent mechanical recoil of the supports or free two-body scattering measurement. In particular the test neither weighs the lightest free charge nor predicts an onset of intrinsic running. The pulse ordering and controller work would also matter in using a phase as a breakup energy.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_23
.venv/bin/python -B -m "$p.momentum_price"
.venv/bin/python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$p.test_momentum_price"
~~~
