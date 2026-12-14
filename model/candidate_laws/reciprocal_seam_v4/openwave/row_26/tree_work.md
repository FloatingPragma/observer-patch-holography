# One pulse calibrates a pair entropy on a tree

**The first contact gains .01151747 radians of exchange action at any of six addresses.** The long-run sum of odd probabilities per sweep rises by .00893146 at one address and .01697495 at another. Choosing the pulsed holder uniformly gives an exact entropy calibration independent of the tree and appointment order.

[Calculation](tree_work.py) · [Rates and archive hashes](tree_work.json) · [Integer checks and controls](test_tree_work.py)

## 2a · What the holders measure

Use the [junction](junction.md) on 291–290–481–483–480 with the extra arm 483–482. The receipt checks Level 4, seed 2026120113, release `20261203-electric-seams-v1`, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. These are simulated follow-ups. Count continuing records from release including waits. At counts 1,2,3 the pairs are respectively (481,483) and (291,290), (483,480) and (290,481), then (483,482). Repeat. A fresh trial runs undisturbed up to the selected test. Record every outcome.

For any tree with n ≥ 2 holders and each edge visited once per sweep, supply three equal-charge colours per holder in a common chart. With probability 3p₀ choose independent maximally mixed colours. Otherwise give every holder the same ray chosen uniformly from the [twelve inputs](../consensus/volume_response.md#compare-the-two-ends). The mean pair projector of those inputs is (I+Swap)/12. This preparation commutes with every swap. It matches the [earlier pair histogram](first_replies.md#one-stationary-information-balance) for p₀ = .2238760453, s = ln[(1−p₀)/(2p₀)] = .5500725326 from the [triple calibration](patch_charge.md). The argument allows any 0 < p₀ < 1/3. A triple has alternating probability p₀/9 here, zero on the [common-plane reference](overlap_reference.md).

Apply the [signed port](../row_27/port_pulse.md) exp(±iθP) with θ = π/6 at just h before its first contact. This is equivalent to pulsing at release because earlier gates miss h. Independent addressing and chart alignment are supplied. At the first contact compare the odd frequency with idle, using the pair sign test or the [one-holder repeat](live_source.md) with odd probability 3−4 Pr(repeat). Multiply the increase by π/2 to read W, the increase of the [active exchange generator](../../SPEC.md#the-local-comparison) in radians for this visit. Fixed electric costs cancel. Controller work and work at later switches are separate.

## Why the first and later readings differ

For common ray q write t = ⟨q|P|q⟩. The squared component of the pulsed ray perpendicular to q is 2(1−cos θ)t(1−t). The twelve settings give mean t = 1/3 and mean t² = 1/6. The independent mixture stays unchanged. The mean weight of the perpendicular component including the preparation lottery is therefore

    a = (1−3p₀)(1−cos θ)/3 = .014664496.

The all-equal component stays symmetric and every odd test annihilates it. No cross term survives in these readings. For the perpendicular part the n possible positions of that colour are orthogonal. A visit acts there by (I+i Swap)/(1+i), exactly the [one-marker experiment](junction_marker.md). Consequently each odd increase is a times the corresponding one-marker probability. At the first incident edge this probability is 1/2, so W = πa/4. The two signs agree. A common exposure at **every** holder leaves all pair histograms at idle.

Write D for the sum of odd probabilities per sweep and D∞ for its Cesàro mean. On the position space each odd projector has rank one even after pulling back through earlier visits. Summing its diagonal over h thus gives one. Hence Σₕ ΔD∞(h) = (n−1)a, already true for each sweep. For uniform h the perturbed ensemble commutes with each swap, so the increase a/n holds on every pair at every age.

Draw one visit uniformly from a sweep. Refine its sign into six even and three odd outcomes as in [first replies](first_replies.md). H is their Shannon entropy conditional on the selected visit, pooling over addresses and colours. No joint history is measured. Let δ denote the derivative at zero fraction of pulsed trials mixed into idle. The idle probabilities are (1−p₀)/6 and p₀/3 within each sign. Differentiating gives

    δH = s δD∞/(n−1) = sa/n,       n δH = 4s W/π.

At six holders this is .00134442 nats per unit fraction. At full fraction the gain is .00132608 nats. The difference is the relative entropy of the new histogram against idle. Neither the derivative nor the finite change is a whole-tree entropy.

## A four-count prediction for a single address

In holder order 291,290,481,483,480,482 the exact ΔD∞/a equals

    (1036, 1580, 1732, 1969, 1094, 1094)/1701.

Choose one repeat with ticket counts (2098,1563,1094,0,1714,948,1088) out of 8505 on the seven contacts through count four in the order above. Five times its pooled odd probability gives D∞ on idle, each pulsed address and their classical mixtures. The test pulls all odd effects back in integer arithmetic. The normalized 21-sweep combination from the marker experiment is invariant under shifting by one sweep, so averaging its translates gives the original Cesàro mean. The tickets reproduce its diagonal divided by five. They fail for general coherent position inputs.

Through count three every individual odd rate agrees on 291 and 290 despite their different D∞. At four counts the seven diagonal rows have rank six. The only ticket freedom is a multiple of (−1,−1,0,2,0,0,0), so at least six settings are needed for this linear readout by then. Absolute error ε on each repeat costs at most 20ε on D∞ and 4πε on W comparing two arms. At ε = .0001 the predicted D∞ difference between 291 and 483 still resolves. The receipt stores rates and differences in units of 10⁻¹⁰.

**2b · Limit.** The measured work fixes this conditional information response on a supplied perturbation. Identifying it with proper stress on a specified region, measuring area at fixed proper volume and establishing a gravitational response remain open. No rest energy or proper clock follows from the exchange calibration.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$m.tree_work"
.venv/bin/python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$m.test_tree_work"
~~~
