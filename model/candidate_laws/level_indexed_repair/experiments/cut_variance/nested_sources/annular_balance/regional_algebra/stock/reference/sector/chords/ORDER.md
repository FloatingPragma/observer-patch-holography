# A test of spherical light travel without measuring an angle

Three marker families A, B and C are reached through three doors at observer 0. Suppose each family lies on one fixed central direction and B and C lie at a common radial depth on each survey. The angular separations AB and AC then have the same order on every survey. Which pair is farther apart on the sky need never be supplied.

On the fast drive every caller counted receipts from its private payer between launch and return. The mirror registered zero handling credits. The two directions on all nine links agreed on all three source preparations.

| Contact depth | A to B and back | A to C and back | B to C and back |
|---|---:|---:|---:|
| 3 | 8 | 12 | 8 |
| 4 | 12 | 10 | 8 |
| 5 | 12 | 10 | 10 |

On the inner survey B appears closer to A. On both outer surveys C appears closer. **No transparent, static, spherically symmetric optical reconstruction gives these as first travel times on the same central directions**, even allowing an unknown positive conversion for each depth. Only A's conversion must transfer across its two calls within that depth. A's designated tick payer changes between those calls. The alignment of radial directions, radial locations of B and C, that clock transfer and the identification of first arrivals must each be checked for a physical survey. The apparatus here guides messages over selected contacts.

## Why the order must persist

In a static spherical optical metric the line element splits into a radial term dx² and an angular term C(x)² dΩ². For fixed radial endpoints consider two angular separations θ₁ ≤ θ₂. Take any path to the more distant direction. Keep its radial history. Map each angular point ω to the point at angular distance min(θ₁, dist(ω,A)) along a chosen great-circle arc from A. This sends the endpoints to directions separated by θ₁. It is 1-Lipschitz because distance to A is 1-Lipschitz and truncation cannot increase differences. Thus every admissible path yields a path of at most the original length. At a regular centre the angular fibre already collapses. Taking the infimum gives D(θ₁) ≤ D(θ₂). This uses angular access to the contracted paths and constrains first arrivals. The radial lapse and optical profile can vary freely. [Static spherical optical metric](https://link.springer.com/article/10.12942/lrr-2004-9)

Allow the duration behind each reading n to lie in k n(1 ± e), with a common positive k for the caller's two readings at a given depth. The inner order survives e < (12−8)/(12+8) = 1/5. The next shell's order survives e < (12−10)/(12+10) = 1/11. Below **1/11 (9.09%)** both orders survive. At the threshold the second pair of intervals touches. This is an instrumental tolerance under the proposed interpretation. It constrains neither physical curvature nor gravity from these guided tickets.

A can have its own radial depth. If B and C differ in optical radial distance by at most δx, append a radial segment of length δx after the angular contraction. In the table's round-trip units let Δ include the resulting two-leg error. The reversal survives whenever 20e + Δ₃ < 4 and 22e + Δ₄ < 2. Angular alignment across depths is still required. [Finite order certificate](Order.lean) · [Read the 54 fast windows](order_read.py)
