# Counting field updates between four local readings

Two receivers on one enrolled hexagon can independently recover how many updates of a calibrated electric field elapsed between their appointments. Each receives four signed flux values in order. The decoder gets neither the opening phase nor the controller's update count. In sixteen traces, eight hidden counts on each of two seams, rounding each reading to the nearest 0.001 in thirds of the elementary charge still identifies the correct count among one through eight. With no launch, all eight counts are compatible. A deliberately irregular interval sequence is incompatible with every constant count in that range. [Local readings and withheld controller log](readings.json) · [Finite-precision audit](check.py)

The Collider camera records the six enrolled gateways of the rank-10 face on the Level 202 radius-3,000 cut. Its run manifest has SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47` on release `20261203-electric-seams-v1`. The experimenter opens that one-face chart on a fresh copy and puts one unit of circulation around it, with zero enclosed charge at every owner. The Collider evolves the declared field at step 1/3. Observer 1597173416 reads toward 1597173419. Across the face observer 1597173463 reads toward 1597173462. The two reads have opposite orientations. Their separate four-record histories suffice. The electric preparation, aperture, fixed step and constant-spacing trials are commissioned. The clock records here count those four appointments. [Collider field implementation](https://github.com/muellerberndt/large-defect-collider/blob/b30909d3633f441f7af13693aebd26621ae0e08f/docs/LSS/electric-field.js) · [Acquisition and exact decoder](measure.mjs)

## Why the count is identifiable

The common signed rim flux is E. One update gives B′ = B − 6hE and E′ = E + hB′. The two-dimensional update has determinant 1 and trace 2 − 6h² = 4/3. At unit spacing its electric samples obey E₀ + E₂ = 2c₁E₁ with c₁ = 2/3. For m equally spaced updates the marker is cₘ = cos(m arccos(2/3)). For a visible middle sample the first three records give cₘ. The fourth tests the predicted next value without fitting anything else. If the second sample is zero, the adjacent triple with a visible third sample supplies the marker. A separately prepared field with zero at the second appointment exercises that case at both ports.

Put Aₘ = 3ᵐcₘ. The cosine recurrence gives A₀ = 1, A₁ = 2 and Aₘ₊₂ = 4Aₘ₊₁ − 9Aₘ. Thus every Aₘ for m ≥ 1 is 2 modulo 3. The reduced denominator of cₘ is exactly 3ᵐ, so even arbitrarily large constant positive integer counts are distinguishable in exact arithmetic on a visible trace. The finite-precision check has the stated eight-count domain. For error at most ε on each sample, a compatible marker must satisfy |E₀+E₂−2cₘE₁| ≤ (2+2|cₘ|)ε on both triples. [Exact records](readings.json) · [Independent rounded-data calculation](check.py)

This gives an operational test of the declared calendar. A listener at ordinary record commits could apply the same decoder without receiving a scheduler label, provided it can observe this calibrated, isolated line at those commits. The released static chart and the commissioned appointments leave that independent joint acquisition open. Allowing the per-update field step to vary also changes the reference line. These readings establish a field-update counter on this instrument. A light speed in physical units requires a surveyed distance and an independently calibrated duration. [Specification, c3 and c6](../../../SPEC.md#declared-construction) · [Remote transfer of the line on a separate aperture](../two_clock_line/README.md)

From this directory, with a sibling Collider checkout and the mounted archive, reproduce the receipt and the rounded-data control.

~~~sh
archive='/Volumes/My Passport/OPH Universes/Reciprocal Seam/20261203-electric-seams-v1/observations'
node measure.mjs ../../../../../../../large-defect-collider "$archive/level202-r3000/manifest.json" > /tmp/cadence-readings.json
diff readings.json /tmp/cadence-readings.json
python3 check.py
~~~
