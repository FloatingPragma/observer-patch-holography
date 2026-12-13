# How much inertia can two comparisons determine?

**On a prepared neutral guide, one speed and one phase predict the stationary line.** Two other readings agree. Using the inferred square-root chart as the action generators gives the wrong phase on a separate comparison.

[Probabilities and controls](shell.json) · [Decoders](shell.py) · [Independent checks](shell_test.py) · [Local action](action.md) · [Exchange signs](../../research/tie_price/README.md) · [Guide](../slice202/threshold.md)

## Speed without a global clock

Work on the alternating path of vacancies and neutral upper singles. At each layer let j run over starts of the active pairs. Write Sⱼ for full exchange and A for the layer of v4 gates. On each triple measure the two [positive sign densities](../../research/tie_price/README.md#the-comparison). The right-running bank is Dⱼ⁺, centred at j+1, and the left-running bank is Dⱼ₋₁⁻, centred at j. Each compares twice the probability of an odd sign on the active pair plus four times the probability of an odd sign on the other pair after the active gate, on fresh copies.

Let R and L be their respective sums. The comparison of interest is the first moment of **all the sign readings** divided by R+L. Reassign the banks after each matching. The [local gate identity](../../research/tie_price/README.md) and its reflection give

    A Dⱼ⁺ A†   = Dⱼ₊₁⁺ + Sⱼ₊₂ − Sⱼ
    A Dⱼ₋₁⁻ A† = Dⱼ₋₂⁻ + Sⱼ₋₂ − Sⱼ.

Sum over j. The exchange differences telescope, preserving each bank. For the new first moment the weights on the right are j+2 and j−1. The corrections are Σ(j+2)(Sⱼ−Sⱼ₊₂) and Σ(j−1)(Sⱼ−Sⱼ₋₂). They cancel after shifting the indices. Use S−I in these differences to obtain finite sums on finite support. The centre therefore moves exactly

    u = (R−L)/(R+L)

sites per layer, or cells of two sites per complete sweep. This holds for finite support (or a finite absolute first moment with vanishing end terms) when R+L is positive, even when occupations spread. It holds before any support or required triple encounters an end, on aligned alternating cuts. Use the [priority conversion](../calibration/INVARIANT.md) before interpreting local counts. The centre tracks a collective comparison, with no claim about the path of a particular constituent or a physical metre.

For example the [separate rounded triple](../calibration/TRIO.md) has sufficient guard for 100 layers. Its exact sign fractions predict a shift of **31.61589637 sites** in those 100 layers. This is a prediction from an existing preparation on its own manifest. The matrix test verifies both moment identities including off-diagonal terms on every coherent input supported in the protected four-site interior of twelve sites with one, two or three uppers.

## Three ways to read the same mode

Use [the new Level 202 route](../slice202/guide.json) from index 640. Release `20261203-electric-seams-v1`, radius 13,952, seed 2026120202, [manifest](../slice202/receipts/level202-r13952/manifest.json) SHA-256 `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`. The path and priorities come from the archive. Coherent launch, isolated ends, matched copies and phase reference are supplied. A sweep takes seven continuing counts here.

Prepare the n-upper [ordered wave](../calibration/INERTIA.md) on n+8 sites. Take four normalized superpositions of the uniform reference plus z times the wave for z = 1, −1, i, −i. Multiply each terminal probability by its measured or prepared squared normalization and average against conjugate z. This isolates the local cross term F. Read the central contiguous n-fold event, its neighbours reached by a density, the same event two sites farther on, and the original event after one and two sweeps. The guard makes these local amplitudes equal to the infinite-mode calculation up to the common normalization. The spread of the whole truncated preparation need not have the infinite-mode velocity.

For an exact mode take R and L from the ratios (QᵣF)(x)/F(x) and (QₗF)(x)/F(x) at the central event, using the bank operators above. These local ratios are eigenvalue readings within the prepared mode family. They are distinct from the positive sums over a whole finite packet. Require F(x) nonzero and check that the second sweep gives the square of the first multiplier. With p half the phase of the cell translation, 0 < p < π/2, the [two branches](../calibration/INERTIA.md) give

    u = sin p / √(n²+sin²p)
    W = 2 atan(1/n) − 2 asin(cos p/√(n²+1))
    δ = 4 asin(cos p/√(n²+1)).

Here W is the lower phase cost per sweep against the uniform mode and δ the separation between branches. The sign ratio follows by inserting the two [bank eigenvalues](../../research/tie_price/README.md#price-on-the-exact-modes). The high branch gives −u.

1. From the launch alone use P = sin p, E = P/u and M² = E²−P².
2. From the translated launch and two delays use E = cos p cot(δ/4) and the same subtraction. This drops the neighbouring sign readings.
3. Eliminate the spatial phase entirely. This follows the question in [Mario’s draft #1334, speed and gain](https://github.com/FloatingPragma/observer-patch-holography/blob/fc995546321d1dd2ebea7bee4a89715ef1c8a1fb/model/candidate_laws/reciprocal_seam/openwave/row_02/dressed_charge/SPEED_SHELL.md). Its charged guide and numerical fit have different dynamics. For registered v4 put a = W/2. Then cos p = cos a − M sin a. Substituting into 1/√(1−u²) = √(1+sin²p/M²) gives cos a + sin a/M on the chosen branch. Thus

       M = sin a / (1/√(1−u²) − cos a).

   This third reading needs one lower mode, the sign imbalance and its temporal phase. It needs no separate translation ratio or upper wave. For a single upper, the local sign reconstruction itself uses the event two sites to the right, also used for the translation ratio. It shares inputs with the other two. Its conditioning worsens at small W.

All three return M = 1, 2, 3 and 9 on the corresponding preparations at two speeds each. The inferred M predicts the separately tested stationary high-branch gap 4 atan(1/M) against uniform, in radians per sweep. It also predicts the product of the moving multipliers, exp(−4i atan(1/M)). The detectors and launches specify the number of upper reports. The inverses do not take it as an argument. Nine neutral reports do not identify either physical nine of OW-15.

## Why the energy question remains open

At fixed u the square-root chart gives E = M/√(1−u²) and P = uE. The action uP−E is additive in M. It predicts **zero** relative phase between a triple and either partition at equal speed. The [direct comparison](action.md) gives 0.04266249 radians for the three singles after four sweeps. Even a common change of units keeps the incorrect zero.

The calibrated conjugates on this guide are K = 2p per cell and W per sweep, with dW/dK = u and action uK−W. The curvature at K = 0 gives W = K²/(4M) + O(K⁴), hence inertia 2M with cell and sweep as units. The phase test rules out substituting E and P for these conjugates. A constant added per conserved upper cancels in all the tested interferences. Measuring a stationary gap or a dispersion curvature cannot fix that constant. No rest energy is assigned to an archived excitation.

Replay from the repository root with `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.transfer.shell`. The saved probabilities are predictions of the specified finite comparison. No statistical precision of a physical apparatus is assumed.
