# A return comparison that cancels the preparation

**C can separate a relative propagation amplitude from the changing preparation.** Retagging the original mark gives the same complex ratio across the stationary variations, whenever the reference resolves it. Launching an additional mark gives a different ratio that varies along every nonzero direction of the tested plane.

[Pulse settings and clocks](guide_echo.md) · [Exact comparisons and full-colour replay](test_echo_ratio.py)

## 2a · Retain the unaltered relay trials

Use the [same registered guide](../row_26/seven_flow.md), release `20261203-electric-seams-v1`, `level202-r3000`, seed 2026120202, manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. These are simulated follow-ups. Keep the half-quiet reference and the X/7 and Y/7 directions. Launch at C5 with just the existing finite rotation c=3/5, s=4/5. The neighbour applies relay sign +1 or −1 to colour 3 immediately after meeting C. C reads its two quadratures on fresh copies at local write n, including waits. All trials count.

For each relay sign, take the difference of the two launch signs divided by 4s. Combine the quadratures as real plus i times imaginary, giving L₊ and L₋. Form

    R = (L₊ − L₋)/(2 L₊).

The + trials already supply the unaltered arm. This uses no additional pulse and no weak-launch extrapolation. Complex gain must be common to the two relay arms.

## What the ratio reads

When k=2 the tag replaces the only mark. Let U(n,t) be the calibrated one-mark propagation from t through n, and V=I+(c−1)|C⟩⟨C| the untagged launch amplitude. For initial one-mark preparation ρ at C5 the unaltered contrast is

    L₊ = U(n,5)CC · ⟨C|ρ V U(n,5)†|C⟩.

Indeed, the tagged launch keeps only the amplitude at C. The signed terminal reading compares its return with the untagged amplitude at C. In the half-difference the opposite relay signs select precisely the part at the relay r at m. This replaces the first factor by U(n,m)Cr U(m,5)rC. The second factor cancels for **any** ρ when L₊ is nonzero. The ratio is a complex amplitude comparison. Destructive interference can make a ratio large even for a weak return.

| Relay | C's read writes | R at the three writes, k=2 |
|---|---|---|
| D6 | 10, 13, 14 | i, (1+i)/2, (17−6i)/25 |
| B9 | 13, 14, 17 | (1+i)/2, (1+7i)/25, (28−3i)/61 |

For k=1 the original mark remains alongside the new tag on successful launches. At D6 read by C10 the reference gives **(528+18107i)/20498**. The determinant of the two real components of R differentiated along X/7 and Y/7 is 1493350/105042001. The check differentiates the ratio of the two affine probability contrasts, with no linearization of the underlying pulses.

At this first comparison both reference |L₊| exceed .017. Absolute error 10⁻⁴ per scalar sign mean gives complex contrast error at most e=√2·10⁻⁴/(2s) in either numerator or denominator. Since both true ratios have modulus at most one here, each ratio error is at most 2e/(.017−e)<.011. Their distance exceeds .119. This tolerance distinguishes the reference values at exact pulse settings. Resolving the derivative needs separate errors on the varied preparations.

## 2b · Which geometric question is still open?

This tests relative propagation through a named neighbour versus the full coherent return. A factor common to both paths cancels. The scheduled contacts, a changing source and an additional interacting tag can yield distinct readings with no change in the guide. A proper distance, absolute flight time or universal response to gravity still needs an independent comparison.
