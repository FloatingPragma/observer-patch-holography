# Does contact strength change with probe scale?

**The reflection phase changes. One fixed interaction predicts the entire change.** On this [alternating tie path](../ties/README.md) the compensated charged and neutral tags give identical position readings. A control that changes one constant contact phase even makes the strength inferred from an incomplete formula pass through zero. The held observations separate that control from the original rule.

[Four-site calculation](study.py) · [Records](result.json) · [Symbolic and finite checks](test_study.py) · [Single-tag modes](../strings/README.md) · [Payment calibration](../tie_code/README.md)

| Mode difference Δ | Measured scale | Reflection S | Inferred g | Last pair at 0,1 | Changed contact, apparent g | Changed contact, last pair at 0,1 |
|---:|---:|---:|---:|---:|---:|---:|
| 2 | 1.78885 | .6 − .8i | 1 | .290698 | .4 | .249658 |
| 3 | 1.30158 | .8 − .6i | 1 | .310546 | −.1 | .323352 |
| 4 | .99228 | .88235 − .47059i | 1 | .286707 | −.8 | .327368 |

## Independent probes

Use fresh preparations on four consecutive sites of the [Level 202 rim](../tie_code/README.md). In order the holders are 1557806145, 1557806147, 1557806144 and 1557804672. The [receipt](result.json) pins release 20261203-electric-seams-v1 and the enrolment digest. The mounted manifest SHA-256 is `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. The archive supplies addresses and links. The experiment supplies sources, compensation, two matched visits and coherent detectors.

Hold exterior ports fixed. On even visits activate 01 and 23. On odd visits activate 12. Measure the terminal addresses immediately after the second visit. The quoted probabilities include every outcome in the normalization. For the phase comparison use separate banks after the first visit.

Use two upper labels (4,4) or a colour and lower (1,5) with a held right charge reference. On every internal link use the prefix charge f in thirds, with zero incoming flux on the left, and reserve 9−f². All single and ordered pair placements are affordable. Each move retains the new link and reserve coherently. The price on each link is common to all placements so its phase cancels. Copying those readings, dropping below budget or adding an independent field phase changes the experiment. Equal occupations stay fixed. The tags preserve their order.

For one tag prepare the four amplitudes (1,w,z,zw) normalized, with

    h = 1/2+it,     w = (h−1−i)/h,     z = (h−1)(h−1−i)/[h(h−i)].

Calibrate w and z by measuring the relative real and imaginary quadratures of sites 1 and 2 against site 0. The comparison includes the correlated electric records. Recover h=(1+i)/(1−w). The measured spatial scale is |1−z|, the magnitude of a two-site finite difference. This dimensionless scale is independent of a pair collision. Use two probes t,u with t+u=1 and Δ=t−u. They have opposite cell momenta. The two product launches use each probe in turn on the left, keeping tag order and the single-mode phase convention fixed. Restrict the product to ordered distinct sites and normalize each launch. No reflection coefficient is placed in the input.

## Contact and the held reading

Write a=(1−i)/2 and b=(1+i)/2 for the stay and exchange amplitudes. For the first launch let h=1/2+it, k=1/2+iu. Compare the complex 01 amplitude with the prediction from the two singles evolving separately. Use the separated 02 amplitude as a common reference. The replay uses ratios, so the separate normalizations cancel. In units with both initial site-0 amplitudes one, the residual for contact phase r is

    M(h,k) = r w(k) − (a+b w(h))(b+a w(k)).

On the alternating infinite path an ordered wave is a sum of the two mode assignments with relative coefficient S. Away from contact each product propagates independently. At an occupied pair the full update agrees with that product rule exactly when M(h,k)+S M(k,h)=0. Translation by complete cells multiplies both residuals by the same factor. After the even layer both terms shift one site with the same multiplier by the [single-tag identity](../strings/README.md). Thus the odd layer gives the same condition. This proves the mode relation. The four-site reading measures its local premise. It does not simulate asymptotically separated packets.

For ordinary ties r=1 and M=−i(h−k+1)/(hk). Hence

    S = (iΔ+1)/(iΔ−1),     g = iΔ(S−1)/(S+1) = 1.

For the control put the same r=(1+iε)/(1−iε) on every occupied pair and keep single-tag motion unchanged. The same inferred g becomes

    g = (2−εΔ²)/(2(1+ε)).

Invert this at Δ=2 only. The replay predicts the second-visit 01 probability at Δ=3 and 4 with this one calibration. In the first product launch with normalized amplitudes pᵢⱼ the prediction is

    |a r p₀₁ + b [a²p₀₂ + ab(p₀₃+p₁₂) + b²p₁₃]|².

A direct two-layer update with all six ordered placements checks it. For ε=1/4 versus zero, probability error below .020 per prediction separates the Δ=4 outcomes. The arithmetic uses ideal counts and phases.

The compensated tie introduces no extra charge-sensitive scattering channel. Neither a physical coupling change nor an onset from the lightest charged excitation follows here. This calculation excludes interpreting these changing reflection phases alone as running.

## Replay

Run from the research repository root. Omit `--mounted` to check the deposited enrolment alone.

    m=model.candidate_laws.reciprocal_seam_v4.research.tie_scattering
    .venv/bin/python -B -W error -m "$m.study" --mounted
    .venv/bin/python -B -W error -m pytest -q -o consider_namespace_packages=true -p no:cacheprovider --pyargs "$m.test_study"
