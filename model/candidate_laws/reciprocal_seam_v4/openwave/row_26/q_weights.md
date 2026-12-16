# Can one fixed energy weighting predict Q's entropy?

**2a · Two placements admit a common calibration. One further preparation
falsifies every such calibration.** A second check holds even the total
field energy fixed. Both tests concern the first trit and the specified
local field ledger.

[Exact contrasts](q_weights.json) · [Calculation](q_weights.py) ·
[Independent field update and certificates](test_q_weights.py)

## What the observers compare

Use the [Q release](q_release.md) and [face energy balance](q_profile.md)
on Level 202 r3000, release `20261203-electric-seams-v1`, shot 0, seed
2026120202, manifest SHA-256
`4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`.
These are fresh simulated trials. After BC then AB and CD together,
A through D close the stock and flux reading sharply. They retain every
word. Face teams then count one free field write from zero magnetic flux
with charges held. Q reads 1597177412→1597177456. The four answers on
AD, AC, BD, BC are a known offset plus (0,4,−4,0)/18. Absolute error
below 1/9 including offset uncertainty suffices.

At the uniform four-word reference Q's probabilities are ½,¼,¼.
Its entropy derivative in bits is δp, where p is the total probability
of AC and BD. Allow arbitrary small changes of the four probabilities
summing to zero. These are supplied launches obtained by reversing the
two material turns on the desired amplitudes, as in the
[preparation check](test_q_profile.py). The original two-input family
alone tests only the balanced direction below.

Let U denote the vector of first-record face energies in units χ/81
with χ=1/108. Form three contrasts for each placement,

    A = U_AD − U_BC,    B = U_AC − U_BD,
    T = (U_AC + U_BD − U_AD − U_BC)/2.

A fixed linear score k must give k·(A,B,T) = (0,0,1). These three
directions span the allowed changes. A word-independent constant per
placement cancels. T stays the same across our settings because the
mean launch field is constant along T and the ledger is quadratic.
A and B test the cross terms with the background field.

## Sharp bound for two placements

Use DE as in the release and move its compensating positive from E to
L in DL, replacing DE=−1 with DL=−1. Each word carries 16χ in both.
Write A,B for DE and X,Y for the corresponding DL contrasts. Number
faces from zero in the receipt's oriented side list, adding 1597170000
to each short address. With eᵢ the face coordinate vectors, the measured
columns give exactly

    65T − 7A + 7B + 5(X−A) + 65(Y−B) = 72(e₄ + e₅ − 2e₀).

Consequently the minimum span of k is 65/144. For a fit, 144k on
faces 0 through 14 can be (0,12,4,8,65,65,19,26,26,0,9,0,9,9,9),
with all other entries zero. Thus for a dimensionless kernel in
[0,R] with positive action transfer Z, the predicted slope in nats is
2πZ Σ Kᵢ δUᵢ/8748. Agreement therefore requires ZR at least
(65/144)·8748 ln 2/(2π) ≈ 435.62. This bound is attainable for
arbitrary face weights. A [physical ball kernel](q_radius.md) has
further restrictions.

## A held comparison and an equal-energy control

On DE add integer circulations before launch, following the indicated
face orientations. The exterior assignments stay fixed through the
material stage. The calculation verifies Gauss sums and unchanged
AB, BC, CD fluxes. A single −1 turn around face 2 gives exactly the
DL contrasts without moving a charge. Now test the held setting with
circulations +1,+3,−1,+3,+2 on 4,5,6,10,13. Its total is 174χ on
every word. Even Q's raw first readings coincide with DE. Yet column
by column,

    A_held = 7A + 25B − 3X − 29Y − 29T.

Every fit must return **−29 bits** for a unit probability transfer
from BC to AD, whose true entropy slope is zero. For a small transfer
of size t the erroneous prediction scales as −29t. The balanced
slope still passes.

To exclude a dependence on total field energy alone, use five DE
settings with unit turns. Signed numbers indicate face and orientation.

| Setting | Turns | 18 × Q offset |
|---|---|---:|
| I | +2 | 1 |
| II | +5 | 0 |
| III | −2, −6 | −2 |
| IV | −2, −9 | −1 |
| V | −2, −10 | −2 |

Every word in every setting now carries **24χ**. Exact propagation gives

    3T + 2AⅠ − BⅠ − 4AⅡ − BⅡ − 2AⅢ + BⅢ − 3AⅣ + 6AⅤ = 0.

The target combination is 3 bits. The absolute coefficients sum to 23,
so at least one slope misses by ≥3/23 bit, even for signed unbounded
weights. This gap concerns exact expectations. With imperfect readings,
include the errors propagated through the proposed weights before
comparing slopes.

**2b · Scope.** This tests a common linear weighting of total local
field energies at the first record. Subtracting a fixed energy per
setting cannot help. Subtracting the background **fields** before
squaring can help. For instance (18·centred Q/4)² reads the noncentral
trit indicator directly. That operation requires a reference and
removes the interference terms in the energy. Other stress terms,
changing apertures and different entropies remain open. These trials
supply no independent proper volume, clock transfer or gravitational
coupling.

Replay with `python -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.q_weights`.
