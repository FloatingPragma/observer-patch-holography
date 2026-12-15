# When does H first see a moving mark?

**H records more late first detections as the GH colour correlation changes.** The first possible arrival stays at two. D's independent reading at six predicts the entire change at H, including its sign, before H reads again. For a lower mark, simply looking at H at seven without checking at two gives the opposite trend.

[Readings](live_range.json) · [Release calculation](live_range.py) · [Independent return formula and tests](test_live_range.py) · [Colour preparation](../row_26/relay_entropy.md) · [Nine-holder clock](../row_26/nine_markers.md)

## 2a · What H, D and G record

Use release `20261203-electric-seams-v1`, run `level202-r3000`, seed 2026120202, manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. The [registration](../row_26/seven_registration.json) and [port records](aperture_clock.json) supply the contacts. The following are simulated trials.

G 1549354373 and H 1549354375 draw uniformly chosen colours in a common basis, distinct with probability w=1/3, 2/3 or 1 and identical otherwise. Their initial odd probability is w/2. All other guide holders except D are independently uniform colours. Replace D's colour with a distinguishable upper 4 or lower 5. This changes the launch at D from the earlier relay. The GH lottery is the same. Keep the charge preparation fixed across w for each mark.

From the cut before DG use the [registered exchanges](../../SPEC.md#the-local-comparison) on the whole nine-holder tree. Count continuing records including waits. In order the seven layers are

    DG, GH, (GI,BC), (CD,BF), (DE,AB), DG, GH.

On fresh copies G counts the mark at one and D 1549354381 at six. H uses two instruments on matched launches.

* **First detection.** Read only presence of the mark at H at two. If absent continue to seven. This supplied binary projection leaves all missed alternatives coherent. Divide the early and late successes S and L by **all** launches and report misses 1−S−L. No earlier inspections.
* **Uninterrupted.** Read presence at H only at seven. This tests whether making the first record changes the answer.

At the first flux setting the two endpoint mixtures give

| Mark | w | S | L | Miss | Mean count if seen | Uninterrupted H at seven |
|---|---:|---:|---:|---:|---:|---:|
| Upper | 1/3 | .249773 | .078269 | .671959 | 3.19297 | .314576 |
| Upper | 1 | .249773 | .080545 | .669683 | 3.21920 | .316899 |
| Lower | 1/3 | .249047 | .058986 | .693390 | 2.96191 | .256867 |
| Lower | 1 | .249047 | .070238 | .680715 | 3.10485 | .251855 |

The ratio R=L/S cancels a common multiplicative factor on both reported frequencies. It changes even though S is fixed. The conditional mean is (2+7R)/(1+R). At absolute error ε=.0003 in each calibrated frequency the ratio error is at most ε(1+.081/.245)/(.245−ε). This separates even adjacent settings in all four trials below. A miss caused by disturbing or failing to register an actual early hit requires a different error model.

## A prediction from a separate holder

Put k=1 for an upper and 4 for a lower. Relative to a colour the mark carries −k in thirds. In the initial field on an outward edge e with value fₑ the price increase for moving the mark outwards is xₑ=k(2fₑ+k)/108. Let aₑ,bₑ be the stay and exchange amplitudes at this detuning [as in the earlier contact calculation](aperture_delay.md#why-the-sixth-visit-distinguishes-the-arms). The charge difference is the same for every encountered colour. Denote the probability at G at one by G₁. Then

    G₁ = |b_DG|²,    S = G₁ |b_GH|².

Just before visit six the total probability of being at D or G is

    T = |a_DG a_DC a_DE|² + |b_DG a_GH a_GI|².

There is only one way to stay on each side until then. At six the two alternatives interfere. An early hit at H cannot get back to D or G by six. Hence D's unprobed frequency D₆ leaves T−D₆ at G among all launches without an earlier hit. Only these can give H a first hit at seven. Thus

    L = |b_GH|²(T−D₆),       ΔR = −ΔD₆/G₁.

The second identity compares any two lotteries at the same flux. It uses neither an absolute clock rate nor a fitted response. As a held check interchange the initial GH and GI fluxes. Both T and D₆, and therefore R, stay fixed. Yet for an upper the uninterrupted H slope per unit w changes from +.003486 to −.014697.

**Why the interference depends on w.** The two paths ending at D at six have scalar coefficients

    A = a_DG² a_DC a_DE,     B = b_DG² a_GH a_GI exp(−4i x_DG).

In the first path G meets H and I as a colour. In the second the original G colour visits C and E from D and returns to G. Each untouched uniform partner reduces the colour turn to z=(2−i)/3 under the partial trace. GH contributes the conjugate mean of the turn. Consequently

    D₆ = |A|² + |B|² + 2 Re[conj(A) B |z|² z (1+(i−1)w/2)].

This proves the flux interchange check. A separate binary record of which way the mark went at one, keeping both outcomes, removes the interference and all w dependence of R. The tests also replay the full simultaneous generators on two sharp controls. In the reduced calculation BC acts on two fresh uniform colours, and A,B,F have no subsequent route to a detector by seven.

## 1 · Electrical closure and physical limits

Orient the links as written. In thirds set DG=6−k, DC=−4, DE=−1, CB=−3, BA=BF=−1, GH=j and GI=7−k−j. Try j=0 and 7−k. Outside the tree hold V and P lower, X a colour and W lower for k=1 or upper for k=4. Set HV=1+j, IW=8−k−j, WP=4−j, PV=1−j, XV=1. H and I both use port 8 to the exterior. The [receipt](live_range.json) gives all addresses. These assignments satisfy outward divergence equal to charge at each holder. Every other link is zero, with the remaining exterior vacant. Each internal electric price counts once per layer. The two probe species require different electrical preparations.

**2b · What has changed?** The two appointment times on H's record stay fixed. The change is in their relative frequencies and can be traced to material interference. Neither a universal slowing of clocks nor a change of proper distance follows. This tests a live material exchange. No transverse field step, pulse handoff or optical arrival assumption enters it.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_27
.venv/bin/python -B -m "$m.live_range"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_live_range"
~~~
