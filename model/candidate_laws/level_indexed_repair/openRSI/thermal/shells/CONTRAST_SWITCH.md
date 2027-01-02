# One interference reading separates two proposed clocks

**2a and 2b · [PC-015017](https://openrsi.foundation/openrsi-physics/commons/p/PC-015017/) · OW-26/27.** Can 19 and 40 select the same experiment before knowing the conversion of payments to duration? Yes. They can choose four gate events by local receipt numbers alone. If the clock in the interferometer passes a separate binary test and the proposed dates give its proper exposure, one conversion predicts **zero** spatial contrast and the other **full** contrast. No frequency or phase orientation enters this prediction.

[Signed records](seven.json.gz) · [Exact replay](contrast_switch.py) · [Binary test](DARK_HOLDS.md) · [Smallest clock for three tests](FOUR_LEVELS.md) · [Reference checks](../../clock/POLES.md)

## Which readings are established?

Use the [seven grants](SEVEN_PLAN.md) at bounded Level 202 opening 1486, command, shift and route zero, thresholds 113 and 118. After first clearance repeat the same purchase 104 times without resetting. Check both intake priorities separately. The receipt counts per purchase are 198 at 19 and R at 40. For $R=150,147,144$ write $d=198-R$, respectively 48, 51, 54. Count from the clearance. At 19 read the incoming count from 40 less 122. At 40 read the count from 19 less 121. Call this adjusted mark $m_i$ at receipt i. The answer is one if the mark rose since the preceding receipt, zero otherwise.

Each station learns R from [one earlier report](DETUNING.md#where-19-and-40-can-trigger-the-pulses). At receipt 15 on 19 the unadjusted readings are 135, 132, 129 in the order above. At receipt 16 on 40 they are 132, 135, 141. No grant label or remote clock reading is needed thereafter.

| Station | First gate | Diagnostic stop | Last gate on the interference trial | Answers at first and diagnostic gates |
|---|---:|---:|---:|---|
| 19 | 75 | $75+d$ | 15519 | 0 then 1 |
| 40 | $97-d$ | 97 | $97+78R$ | 1 then 0 |

Both the ordinal and the mark increase by d between the first two columns of dates. The replay checks those differences, the preceding marks and the end dates on all seven rows.

## Which instrument has to pass the test?

Try $t_i=pi+qm_i$ up to local origins, with common proper units at both stations. One period then costs $A=198p+Rq$ on 19 and $B=Rp+198q$ on 40. Both proposals admit dates respecting every endpoint mark. Even aligning all terminal receipts works in that comparison, by adding $2q$ at 19 and $4q$ at 40 before converting the periods as in [the order check](DARK_HOLDS.md#the-same-local-record-on-two-proposed-clocks). This is an existence check. The gate rule uses no such alignment.

On fresh copies prepare the same clock at the first gate. Stop one copy immediately and the other at the diagnostic stop. Require a fixed detector at **one** station to give the two answers above with no mark, date, gate identity or other side information. Between gates let the clock evolve autonomously under the same Hamiltonian H used on both arms. The diagnostic separation is $\tau=(p+q)d$. Perfectly distinguishable answers imply orthogonal vectors, purifying a mixed input if necessary. Therefore

```math
C(t)=\operatorname{tr}(\rho e^{-iHt/\hbar}),\qquad C(\tau)=0 .
```

Run the interference trial on the same preparation with **no diagnostic readout**. Activate the internal evolution on each arm from its first to its last gate. The starts may be staggered. Require coherent storage outside these intervals, matched transport, switching and reunion, no leaked path record and the same calibrated external overlap and losses as for a nonzero equal-evolution reference. Count failures on the registered trials. Check [differential shifts](DETUNING.md) and the [reference variation](../../clock/VISIBILITY.md#records-and-test). With those controls the spatial interference term after tracing out the clock is multiplied by $C(T_{19}-T_{40})$ up to scalar phase.

## Hold out one reading

The actual index and mark differences on the chosen gates give $T_{19}=78A$ and $T_{40}=78B+\tau$. Consequently

```math
T_{19}-T_{40}=d[78(p-q)-(p+q)],\qquad W=|C(T_{19}-T_{40})|^2 .
```

| Receipt price p | Mark price q | Excess exposure at 19 | Normalized squared contrast W |
|---:|---:|---:|---:|
| 20 | 19 | $\tau$ | 0 |
| 79 | 77 | 0 | 1 |

This test uses a single selection of events on each row for both proposals. A resolved intermediate answer can reject both. A clock driven by each incoming message can reproduce the binary archive while an unrelated internal clock stays bright on both trials. That control exposes the unproved premise. Establish that the same isolated clock passes the stopped-copy test and accumulates these proper exposures, including the relative gain between stations. Neither the archive nor the [OpenRSI review](https://github.com/OpenRSI-Foundation/physics-commons/issues/16888) supplies that experiment.

## One local timing measurement gives both predictions

Use the [bracket at 40](RELAY_DATES.md#one-test-inside-a-purchase-at-40). On row 4 the adjusted marks on receipts 6, 7, 8 are 2, 2, 5. On row 7 they are 2, 5, 5. Reserve row 7 as a check. On row 4 measure the fraction f of the interval from receipt 6 to 8 that has elapsed by receipt 7. Use an independent timer. A calculation of f from the proposed prices alone cannot test them.

Within this two-price family, row 7 must give $1-f$. Row 4 fixes the ratio of prices without identifying a time origin, frequency or unit. With $c=q/p$ and a matched stationary period ratio $x_R$ the predictions are

```math
f=\frac{p}{2p+3q},\qquad c=\frac{1-2f}{3f},\qquad x_R=\frac{198+cR}{R+198c},\qquad \frac{T_{19}-T_{40}}{\tau}=\frac{389f-79}{1+f}.
```

Thus $f=20/97$ predicts a dark fringe and $f=79/389$ a full fringe. They differ by more than 0.003. If f changes to g the absolute change of the last ratio is $468|f-g|/[(1+f)(1+g)]$. Multiply by the diagnostic separation to propagate this uncertainty into the exposure budget. For other ratios, knowing a single overlap zero generally leaves the contrast at the new separation open. Test transfer to the other grants, both arms and the longer gates independently.

Receipt 8 also shows why the preparation matters. Its date $8p+5q$ is identical on both rows with a common origin. The bit is one on row 4 and zero on row 7. One identical isolated clock started at clearance with one fixed detector cannot answer both at this date. The two diagnostic gates above demand fewer answers. This is a control against extending a sparse test to the full incoming word.

## Choose the clock independently with light or timing

Use rows 7, 2, 1 for a, b, c. At the same two supported stations test the stationary conversion $x=A/B$ by repeated signals. In the [static spherical vacuum band](FRINGE.md#what-the-launches-determine) at fixed surveyed radii and common cosmological term, the dimensionless initial turn of light at 40 is affine in $x^2$ and that at 19 is affine in $1/x^2$. At each station subtract the turn on c from those on b and a and divide the two differences, b over a. Call the ratios u on 40 and v on 19. Both denominators must be resolved. Then

```math
u=\frac{x_b^2-x_c^2}{x_a^2-x_c^2},\qquad v=\frac{x_b^{-2}-x_c^{-2}}{x_a^{-2}-x_c^{-2}} .
```

| Prices | u | v | Squared contrast on each row |
|---|---:|---:|---:|
| 20 and 19 | 0.495396 | 0.495908 | 0 |
| 79 and 77 | 0.495524 | 0.495780 | 1 |

The [exact fractions](contrast_switch.py) lie on opposite sides of 0.49546 for u and 0.49584 for v. Compare simultaneous intervals before choosing. Ratios alone cannot fix an independent constant gain between stations. To predict the fringe require the common unit and the full gate calibration above. Keep both proposals when the errors permit both. Any other proposal must be tested on its own predictions.

There is also a timing test on row 7. Add the ranges of the two incoming issue-to-receipt delays from 8 to 19 and from 23 to 40, in 19's units, and divide by p, the price of a gap with unchanged mark. The [two paths](TWO_LINKS.md) give strict lower bounds $403/820$ and $9672/(493\cdot79)$ respectively. Thus an independent upper bound of one quarter excludes the first. The second admits such a bound with free clock origins under that posting model. Its construction uses a separate choice of offset. These ranges include handling delays.

## A finite error budget

With each diagnostic error probability at most $e\le1/2$, [the two detector effects](DARK_HOLDS.md#what-a-passive-clock-predicts) give $|C(\tau)|\le 2\sqrt{e(1-e)}$. Suppose the excess exposure misses the actual diagnostic separation in the dark case or zero in the bright case by at most $\delta$. If occupied energies span width D, remove the midpoint phase to bound the amplitude change by $D\delta/(2\hbar)$. Add any independent allowance for other amplitude changes to get h. Allow an additional absolute error $\eta$ on normalized squared contrast including reference uncertainty. Then

```math
W_{\rm dark}\le(2\sqrt{e(1-e)}+h)^2+\eta,\qquad W_{\rm bright}\ge\max(0,1-h)^2-\eta .
```

For example $e=0.01$, $h=0.05$ and $\eta=0.02$ give a conservative ceiling of **0.0825** and a floor of **0.8825**. These are illustrative tolerances. No fringe or optical turn is reported here.

Run **python3 -IBS contrast_switch.py** for the local triggers, gates, comparisons and example.
