# Isolate the central field cost without removing the supplier

**Four placements of the other lower force a common radial field contribution of 1/12.** Each observed total is greater. The procedure needs no isolated trial and no arbitrary allocation of crossing links. It also shows exactly where a proposed inference to the electron mass needs more evidence.

[Four records](radial.json) · [Decoder](radial.py) · [Native replay](meter.mjs) · [Finite proof](Radial.lean) · [Alternative prices](test_radial.py) · [Pair and controls](README.md)

## Four copies of the same opening

Take the [ten contacts](README.md) around 1553777120, release 20261203-electric-seams-v1, run level202-r7904, manifest SHA-256 c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac. As there, omit 155377 from each address below. These are simulated follow-ups. Keep the first 6928–6931 exchange forward. Leave the lower at 7120 and all three of its balancing neighbours untouched. The other lower at 7122 can change places with a colour. Try staying there, moving to 7041, moving through 7041 to 7043, or moving to 7134. Park propagation during the exchanges. On each release both ends read each link with opposite signs. Compare records at equal local counts under c3.

| Other lower | Magnetic mean at count one | Stationary electrical work |
| --- | ---: | ---: |
| 7122 | 0 | 5/24 |
| 7041 | −4/3 | 53/216 |
| 7043 | −8/3 | 77/216 |
| 7134 | 0 | 31/72 |

Measure each price W from the release readings and the first magnetic mean as in the [pair measurement](README.md). Separately recover the constant part h of each voltage from three successive electric readings. On this single loop the oscillatory part satisfies u₂ = 4u₁/3 − u₀. Thus h = (3E₀ − 4E₁ + 3E₂)/2. Predict E₃ = 2h/3 + 4E₂/3 − E₁ and check it on fresh records. The native replay verifies all forty signed predictions.

For each pair of placements i,j sum hⱼ − hᵢ along the path from i to j. The change in divergence is +4 at i and −4 at j. Since the stationary difference is a gradient, four times this path sum equals its squared norm. Dividing the path sum by nine gives the squared distance dᵢⱼ in this experiment's /36 work convention. The six values in table order are 10/27, 16/27, 4/9, 10/27, 22/27 and 28/27. All readings here are exact expectations on the declared apparatus.

## How much must belong to the centre?

Apply the [companion response argument](../../../row_14/partner_reference/README.md) with two explicit premises.

1. The centre's common field contribution M covers the outward sum −3, so M ≥ 1/12 by the [three-contact inequality](Pair.lean).
2. The remainder Wᵢ − M is the squared norm of some response rᵢ and the distances between responses are the measured dᵢⱼ. One realization subtracts the fixed field with outward reading −1 on the three contacts. The remainder is orthogonal to it. Its differences reproduce every measured distance.

The [finite variance identity](Radial.lean) gives

    M + ‖mean r‖² = mean W − (sum over i < j of dᵢⱼ) / 16
                  = 67/216 − 49/216 = 1/12.

The lower bound leaves only M = 1/12. Ignoring circulation and averaging the uncorrected fields would instead give 1/8 in work. If the mean price and the six distances are known only within ε and δ respectively, the upper bound can increase by ε + 3δ/8.

Four is minimal for a convex comparison with this fixed centre, three fixed positive neighbours and a second lower balanced by three more colours. Each remaining site must have zero mean charge at equality. If it holds the second lower with probability p, the greatest attainable mean is 1 − 4p. Therefore p ≤ 1/4 and at least four placements are necessary. These four attain equality.

## The material control

Replacing a stock price by load/12 + a times its charge in thirds gives two nonnegative examples at a = 1/36 and a = −1/12. Both assign exactly 5/6 to the ten singles together. They agree on every transfer in this experiment, all electrical records and all work differences. Yet the lower's own added material price is zero in the first and 1/3 in the second. Adding the radial contribution gives 1/12 or 5/12. These are countermodels for this instrument, with no assertion that either assignment holds physically.

The calculation requires W to be the measured **field** work. A shared unmeasured material cost would add a constant to the inferred upper bound without changing a single distance. To apply the same argument to total rest energy requires absolute total work and an independently supported residual calibration for that work. A further neutral total at fixed inventory would leave the two examples tied.

From RER run `python3 -B -m model.candidate_laws.reciprocal_seam.openwave.row_02.enclosure.pair.radial ../large-defect-collider`. Run the same Lean and pytest commands as for the [pair](README.md) with files Radial.lean and test_radial.py.
