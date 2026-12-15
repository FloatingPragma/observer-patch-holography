# Can the registered survey see the source at C?

**The electric cuts, calibrated directions and individual port frequencies agree on both source changes. Coincidences of the same port filters do respond.** In fact a natural average of these coincidences reproduces exactly the sign statistic used for the regional entropy. Using it as an area without a geometric calibration would check the source twice.

[Direct checks](test_colour_survey.py) · [Registration](seven_registration.json) · [Port calibration](test_seven_registration.py) · [Source variations](guide_balance.md) · [Regional signs](guide_entropy.md)

## 1 · Which changes can reach a field detector?

Use A through G on release `20261203-electric-seams-v1`, run `level202-r3000`, seed 2026120202, manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. The archive gives the slots and priorities. Supply the [one-mark release](seven_flow.md), aligned copies, one local write per visit including waits, fixed exterior at G and fresh unprobed copies at each stop. At five use X/7 and Y/7 about the [half-quiet reference](guide_entropy.md). These are simulated follow-ups.

Both outside contacts, of priorities 9 and 11, meet G. For each of the six internal links the side away from G has no other enrolled exit. Thus every such link is a bridge even if the exterior reconnects. Summing charge on that side fixes each oriented reading. In BC, CD, DE, DG, BF, AB order the fields in thirds are (3,4,−1,6,−1,1) for **every** mark position. Each exchange of two colours preserves these readings. The common electric price is 64/108 per visit. As a control, with one neutral upper replacing the mark and total exterior six, putting it at B or C changes BC from 2 to 3 with every other internal reading fixed.

A closed face walk crosses a bridge equally often in both directions. It has zero signed incidence there. A curl update cannot feed a bridge and an electric impulse confined to one cannot drive a face. In a planar face survey A through F consequently share one face at their corners. G may see another between its outside contacts. For the [inherited field pilot](../row_27/pilot.md), the same face chart, transverse preparation and impulse at a matched stop give the same records when stocks are then held. The free field update has no colour argument. Its signed linear transfer is also independent of a common background within each impulse pair. No Level 202 face flight is assumed or timed here. The [registered release](../../SPEC.md#what-stays-fixed) does not evolve spherical radiation and mobile matter together.

## 2a · How joint port reports evade the null

The two changes have zero diagonal at every stop. Each holder therefore sees the same mixture of colour 1 with weight 6/7 and colour 2 with weight 1/7. This fixes **any** single terminal port law on unprobed copies. It leaves open what B, C and D can see when they pool same-copy answers.

On each trial choose the same uniform one of the twelve calibrated settings m for all three holders. Supply aligned colour bases and simultaneous terminal filters. Give +1 for the colour projector Pₘ, −1 for its conjugate and zero otherwise. They are orthogonal tests. Retain all trials. Write R for the mean of the sum of the three pair products. This is an additional use of the [direction detectors](../../research/carrier_motion/README.md), distinct from delivering a prepared polarization.

Let Jₘ = Pₘ − conj(Pₘ), and write its 1,2 entry as i zₘ. Its diagonal vanishes. In the one-mark sector a product of two such readings can only exchange the mark between the tested sites. Hence at ports m and n the product mean for i,j is 2 zₘ zₙ Re ρᵢⱼ, where ρ indexes the seven possible mark positions. This array has rank at most one in the port settings. The calibrated direction Gram matrix tr(Jₘ Jₙ)/2 has rank three. At m=n=1 the signed product vanishes, while at m=n=0 the gain z₀² is (1+1/√5)/2. Both settings have unit calibrated length.

The twelve zₘ² average to 1/3. In a separate trial of the regional ± sign test the i,j product mean is 2 Re ρᵢⱼ. Three signs agree precisely when the sum of their pair products is three, otherwise the sum is minus one. Thus **on every one-mark preparation**

    Pr(three equal signs at B,C,D) = (1 + 3R)/4.

This is an identity of means across protocols. The individual port outcomes may include zero. The check projects all 27 local outcomes for each setting and compares the effects on the whole local support.

At five the slopes of R on X/7 and Y/7 are (−4/21, 0). At six they are (−4/21, −4/21). The supplied two endpoint mixtures differ by 1/16 of the tangent, so each nonzero difference is −1/84. An absolute error below 1/168 per arm separates that reading from zero with exact settings. At the reference the entropy slope is −(3/4) ln(5/3) times the slope of R.

## 2b · What has been excluded?

The prepared pilot Gram matrix, enrolled connections, aligned count schedule and archive are held fixed. Any shell or volume computed solely from these and the unchanged one-site frequencies or electric cuts is unchanged. It would fail a requirement of nonzero volume response to X at five. This does not identify a physical clock rate, area or volume. Separate [colour arrivals](../row_27/seven_probe.md), phase comparisons, intervening measurements and source-dependent reconstructions remain distinct tests. Even the exact agreement of the port statistic with the required sign pattern would need an independent link to proper ranges or area.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_colour_survey"
~~~
