# Can two holders recognize the transfer without a second launch?

**Three consecutive electric readings on the shared contact suffice.** The holders need neither a comparison launch nor the elapsed count. On the 26 certified contacts the reader recovered the original write on every one of 1,230 simulated windows across all 82 possible local patterns. In the archived draws there were 14 transfers and 12 zeros. Three zeros give oscillating readings later. A detector that takes oscillation alone as evidence of a transfer makes three mistakes.

[Scope](DESIGN.md) · [Collider](raw.mjs) · [Raw readings](traces.json) · [Reader](read.py) · [Results](result.json) · [Terminal instrument](meter.py) · [Checks](test_reader.py) · [Lean](Pointer.lean)

## The comparison

Use the [same Level 202 openings](../README.md), release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. On 1562455092 toward 1562455080 the opening is zero. The three raw readings at counts 14 to 16 start near −0.056, −0.438 and −0.812 in thirds of e. The motion comes from a different opening. Each observer reads along the shared seam. Reverse the opposite end's sign to agree on orientation. The electric unit, area-weighted update, continuing comparisons and common zero of the initial electric increments are supplied. The reading at count zero is archived for one draw. All later comparisons, other local outcomes and instruments are simulations.

Call three consecutive reports a,b,c. Compute

    g = (9a − 11b + 9c)/7,       m = max(|b−a|, |c−b|).

Record +3 above g = 15/14 and −3 below −15/14, otherwise zero. Independently report motion if m exceeds 1/22. Accept a changing local transfer only when both tests pass. A constant copy fails the second test, even if it has the right charge. In 27 of 41 zero patterns even the motion vanishes. The trace alone then cannot distinguish a zero branch from an absent opening. The 82 patterns count different local possibilities once each. They carry different probabilities across contacts.

The [raw traces](traces.json) follow contact order in the results. Each bank uses lexicographic zero or write choices with the last strict edge in rim order varying fastest. Each entry contains 17 rational readings including launch. The reader receives three numbers only. We used every sliding window and separately injected a magnetic change and an electric change together outside the faces. The outside control changed its reading. Every shared reading was identical on both runs.

## Why the exterior drops out of an absolute reading

Use d, u, N, C and A of the [two-face proof](../README.md). Let j identify the shared seam and s its unit vector. Since Cᵀs = Au dⱼ/N,

    Cᵀ(s − d dⱼ/(7N)) = 0.

Thus G = Eⱼ − dⱼ x/(7N) stays constant even on the full raw field, where x = dᵀE. The shared reading sees **one** rotating coordinate and G. This proof uses both complete face boundaries and the verified incidence at their neighbours. Arbitrary exterior activity under the free update drops out. New sources on the aperture or a different chart would require another test.

Write t for the initial transfer in thirds, X for the sum of all sharp writes on the two faces weighted by d, and f = dⱼ X/(7N). With zero initial magnetic displacement the absolute reading at count n is G + f rₙ with G = t − f, r₀ = 1, r₁ = 2/9 and rₙ₊₂ = 11rₙ₊₁/9 − rₙ. Consequently g = G at any start. For every allowed assignment of the neighbouring writes, direct enumeration gives

* For zero transfer, |G| ≤ 3/7.
* For a transfer, G has the same sign, |G| ≥ 12/7 and 3/7 ≤ |f| ≤ 9/7.
* Whenever f is nonzero, |f| ≥ 3/14.

An absolute error ε on each raw value changes g by at most 29ε/7. Any ε below 9/58 separates the classes. The [three-reading identity](../Confined.lean) gives 261m² ≥ 49f², so a nonzero oscillation gives m ≥ 1.5/√261. Zero gives exactly zero. Both classifications tolerate ε = 1/100 as m changes by at most 2ε. The amplitude bound |rₙ| ≤ 6/√29 follows from the positive conserved form. Even at the most unfavourable phase the active reading keeps its sign and magnitude at least 3 − 9(1 + 6/√29)/7 > 0.28. Initial magnetic displacement can change this last guarantee while preserving the constant estimator.

## Does the frequency identify a transfer?

Fit the first five values only. Subtract successive readings to give four differences D₀ through D₃. Choose i = 1 or 2 with larger |Dᵢ|. When it is nonzero, (Dᵢ₋₁ + Dᵢ₊₁)/Dᵢ predicts the recurrence coefficient. Advance the differences with this coefficient and integrate from the fifth value. All 660 held values agree exactly. The 27 flat patterns have no resolved frequency. All 41 transfers and 14 other patterns with zero transfer give 11/9 and hence angular rate arccos(11/18) per comparison. This exploratory holdout tests the arithmetic on later values. The known aperture geometry predicts the same rate. An independent rest-energy relation remains open for [row 3](../../../solutions/row_03.md).

## What one quantum detector can do

The raw trace is a sharp field simulation. With c4 and c5 it predicts conditional means on repeated preparations of the same sharp word. Successive sharp measurements on a single quantum copy disturb one another. In the vacuum convention of the [oscillator proof](../../quantum_flight/PROOF.md), write p = dⱼ²/(7N) and ω = √(203)/6. The seam sees a single transverse quadrature of variance 63p/ω, giving standard deviation 2.75 or 2.38. The raw error bounds above do not describe this noise. Estimating conditional means requires separate calibrated copies at each count.

There is a separate single-copy way to read the **stationary part** locally. Assume the c4 bracket and an ideal coherent pointer with [Q,P] = i, initially independent. After the free wait couple it to this seam three times with unitaries exp(−i w Eⱼ P), weights (9,−11,9)/7. Keep it isolated between contacts and read it only at the end. In terms of e = Eⱼ − G and v = dⱼ y/(3N), the free step is

    v′ = v − 7e/9,    e′ = e + v′,    [e,v] = iK,    K = 7κp/3.

Here y = uᵀΦ. A pulse shifts Q by w(G+e) and v by −KwP. Two steps between three pulses give exactly the unprobed final e and v, with

    Qout = Q + G + 99 K P/49,       Pout = P.

Measure the **single** outgoing quadrature Qout − 99 K Pout/49. There is no joint sharp Q,P read. [Lean](Pointer.lean) checks the scalar cancellation and [tests](test_reader.py) check the full commutator matrix and the pulse order. With a centred minimum-uncertainty Gaussian pointer of standard deviations 1/4 and 2 and zero covariance, normal tail integration gives worst signed classification errors 0.005064 at p = 2/7 and 0.000304 at p = 3/14 across all backgrounds listed. Reading Qout without the correction can give error above 97%. The precision, couplers, weights and final quadrature are supplied. The detector can dephase different G sectors. It cannot also certify the original interference.

## What this establishes

This strengthens the persistence comparison on these contacts. Their discharge produces a compact changing field and local observers can recover the original transfer. A stored charge plus a geometric oscillation gives these same records. The earlier register searched for persistent projections, so the layout selection has that history. No unconditional frequency in the universe, moving particle identity, independent mass calibration or full OpenWave mark follows.

From the repository root with the same dependencies as the parent experiment, run

```sh
python3 -B -m model.candidate_laws.reciprocal_seam.openwave.row_04.confined_birth.single.read --collider
python3 -B -m pytest -q model/candidate_laws/reciprocal_seam/openwave/row_04/confined_birth
(cd Lean && lake env lean ../model/candidate_laws/reciprocal_seam/openwave/row_04/confined_birth/single/Pointer.lean)
```
