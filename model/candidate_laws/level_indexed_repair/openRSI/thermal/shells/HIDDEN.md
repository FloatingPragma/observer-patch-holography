# One payment lets 19 distinguish two possible sources

**2a and 2b · OW-26 and OW-27 · Level 202 opening 1486.** Observer 19 can distinguish a net fraction of 520/1014 from 521/1015 at station 3 on this pair of preparations. After clearance give one unit to 3. In the first case 19 receives nothing. In the second it receives **one payment from 8**. Before the intervention the complete signed books outside the two donors and both endpoint mark histories agree. This puts a limit on any local clock built from those records.

[Plan](HIDDEN_PLAN.md) at [60a53c5c60](https://github.com/FloatingPragma/observer-patch-holography/commit/60a53c5c60c06eb90d8d1673ece174f9553d2007) · [Native records](hidden.json.gz) · [Acquisition](acquire_early.py) · [Independent replay](hidden.py)

## The measurement

Use the same cleared opening as [the eighteen purchases](EARLY.md). Command, route and shift are zero, thresholds 113 and 118. Assign the trial identifier before choosing 520 or 521 units for 3. Give 10 the remainder of 1040. The pair was selected by a finite replay. The existing 520 books match the new acquisitions. Each preparation and probe is repeated separately at both priorities and with both worker traversals.

Through the first clearance the receipt counts at 19, 8, 21, 38, 23, 10, 3 and 40 respectively are **156, 468, 234, 234, 468, 494, 494, 156** in both cases. Only 3 and 10 have different signed books. The two donors can compare net funding from issues minus receipts. At 3 there are 1014 or 1015 issues, with 494 receipts. Withhold this book from 19.

From independent copies of the first clearance make a purchase and clear again. Let 19 record the number of new receipts, payer and carried mark of 40.

| Follow-up | After 520 | After 521 |
|---|---|---|
| One unit at 3 | None | One from 8, mark 276 |
| One unit at 10 | None | None |
| Three units at 3 | One from 8, mark 276 | One from 8, mark 276 |

**Why the middle row matters.** At 10 the first choice pays 3 and the second pays to collection. Neither delivers a payment outside the donors. At 3 the first choice pays straight to collection and the second pays 8, whose next door pays 19. Three units visit every door, and 19's signed entries and carried mark then agree. The first two tests were predicted. The three-unit mark comparison was exploratory.

In the one-unit test at 3, add 520 to the new receipt count at 19 to recover the original grant X. Divide X by $494+X$ to predict the withheld fraction. The silent case needs the supplied clearance boundary. The experiment gives no deadline for detecting silence on an independent physical clock. It establishes an active measurement on these preparations, without access to the donor ledger. It does not give a general inversion for arbitrary purchases.

## The constraint before the probe

Suppose the original eleven purchases and this additional one are in the same [stationary comparison](BEARINGS.md#who-measures-what). Keep the endpoint radii, cosmological term and clock gains fixed. Permit each endpoint clock to use its entire local signed record, all its received peer marks and the same boundary convention. Require identical durations for identical such inputs. A different record of the grants or a separately measured final wait would change this hypothesis.

Then both endpoint durations agree between 520 and 521, so their ratio agrees. Write $f_i=r_i-\lambda r_i^3$. For a shared stationary interval the squared proper duration ratio is

```math
\frac{T_{19}^2}{T_{40}^2}=\frac{r_{40}}{r_{19}}\frac{f_{19}-2M}{f_{40}-2M}.
```

The [earlier changing ratio](SCAN.md) under the square-root assumption forces $f_{19}\ne f_{40}$. The expression is injective in M on the static domain. Thus **these clocks require equal mass on the two trials**, independent of the duration formula on the extra trial. A strictly increasing mass assigned to the observed fraction cannot coexist with all those premises. In particular the [corrected count](CANCEL.md) at 19 would increase by $3/26$ and at 40 decrease by $3/26$. Neither endpoint can infer that change from its own listed inputs. A [fit on eighteen settings](SMALL.md) cannot be extended locally in that way.

## One withheld gravitational comparison

On matched copies **before** the probing purchase, let 19 measure the [cloud shape acceleration](TWO_READINGS.md) $\Delta=3M/r_{19}^3$ with the same local standard at a fixed radius. Compare $G=\Delta(521)/\Delta(520)-1$ for a positive reference mass. The two source fractions agree at every one of the original eleven purchases. The clock argument alone requires no specific mass formula.

| Extension to 521 | Predicted G |
|---|---:|
| Same durations for identical endpoint records under the assumptions above | 0 |
| M proportional to net debit divided by actual issues at 3 | $19/20300$ |
| M proportional to net debit divided by issues corrected for partial turns at 3 | $193/175905$ |

In the second line use $(521/1015)/(520/1014)-1$. In the last replace 1015 by $1014+87/104$ from [the balance equations](CANCEL.md). Either varying mass needs a clock distinction or another change to the common assumptions. Absolute uncertainty below 0.00008 on G separates the three prediction intervals. This concerns total uncertainty on the ratio, including registration and preparation error.

The receipt test establishes which net fraction the probe can identify. What remains open is whether that fraction couples to the tide, with the stated radius, clock and source correspondence. A measurement made only after the extra purchase could include gravity from the intervention itself.

Run **python3 -IBS hidden.py** here. For native regeneration run **python3 -B acquire_early.py --hidden**.
