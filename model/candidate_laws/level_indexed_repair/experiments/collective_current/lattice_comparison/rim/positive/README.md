# Can U predict three later signs and a positive correlation?

**2a · OW-03/30 · Retrospective.** Yes, on a smaller disturbance and for a different reading. With one extra grant anywhere on the rim, U's first six signs predict **all three later signs on 120 of 120 releases**. Ten of those releases already disagree with the earlier prediction for the [two currents](../README.md). Extending the sign prediction by one more mark gives two failures.

Use opening 54 on the first bounded Level 202 patch with ordinary priority. Take the [four paid preparations](../../../phase_transport/half_rate/independent_time/price_current/resting_pair/README.md) and add the smallest positive disturbance, one unit at one of 30 rim workers, at release. No further funding or command. On its own book U (65180) takes the alternating receipts from P and S, starting at P5. Record $y=+1$ if C (65183) pays in that intake and $-1$ otherwise. No duration is assigned to an intake.

## First predict an unprocessed reading

On each release compare four origins, P5 through S6, with equal weight. Write $v_j=(y_j,\ldots,y_{j+3})/2$ and $C_j=v_0\cdot v_j$. Test stationarity, $v_i\cdot v_j=C_{j-i}$ for $j\ge i$. This is a claim about these measured products.

| Capture | Resting bill | Signs through S7 | $(C_1,C_2)$ | Forecast P8, S8, P9 |
| --- | ---: | --- | --- | --- |
| Neither | 4 | + − + − + − | $(-1,1)$ | + − + |
| A or B | 3 | − − + + − − | $(0,-1)$ | + + − |
| Both | 2 | − + − + − + | $(-1,1)$ | − + − |

All vectors have unit norm. A product of $-1$ forces opposite vectors. Under stationarity, every shift of one mark on the first and last rows, or two marks on the middle row, must reverse the sign. The [checker](read.py) forecasts the disjoint three-mark suffix before comparing every product through P9. This fit has a stationary extension by repeating the indicated signs with a uniform starting phase. A classical cycle suffices.

## A second prediction without telling the reader which bill was paid

Average adjacent signs, then average adjacent results, repeating $m$ times. Let $F_m$ be the mean square of the first four outputs at that depth. This uses exactly the first $m+4$ signs. For a stationary extension with unitary shift $S$ the average acts by $(I+S)/2$. Its squared response therefore has moments

$$
F_m=\langle y,T^m y\rangle,\qquad T=(2I+S+S^*)/4,\qquad 0\le T\le I.
$$

Here the inner product averages over starting phase. Both reflection matrices $F_{i+j}$ and $F_{i+j+1}$ are positive semidefinite because they are Gram matrices of $T^i y$ and $T^{i+1/2}y$. The sign correlations themselves can be negative. The positivity concerns this specified averaging operation.

At each rim site give each of the four preparations one vote, hiding its label. The first four powers, through P8, are $1,1/4,1/8,1/16$. In **any** positive contraction fit,

$$
F_3-F_2+F_1/4=\int \lambda(\lambda-1/2)^2\,d\mu(\lambda)=0.
$$

The only possible weights are half at zero and half at $1/2$. This predicts $F_4=1/32$ and $F_5=1/64$. All 30 sites agree. The fourth calibration number matters. A stationary binary control repeating $(+,+,-,+,-,-,+,-)$ with eight equally weighted origins has the same first three powers, then $3/32$.

With labels restored, either single gives $F_m=2^{-m}$ through $m=5$. Neither and both give zero after the first averaging. This separates odd from even savings. It cannot distinguish the two even bills. These predictions use only the first three powers within each preparation. Equality $F_2=F_1^2$ forces a single spectral value by zero variance. The averaging depth is chosen by the reader. Its decay cannot be interpreted as a measured rest energy, and the votes supply no quantum probabilities.

## Where the fit stops

At site 63134 either single gives **+** at S9 where the stationary signs predict **−**. Now $F_6=73/4096$ instead of $1/64$. With three, six or nine extra units at that site the discrepancy starts at S7. On either single, even after averaging over all 30 locations, $F_1=1/2$ and $F_2=119/480< F_1^2$. No positive contraction spectrum can explain those powers.

| Extra units | First miss at power 2 | At 5 | At 6 | All through S9 correct |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 0 | 0 | 2 | 118 |
| 3 | 2 | 0 | 6 | 112 |
| 6 | 2 | 1 | 12 | 105 |
| 9 | 2 | 1 | 18 | 99 |

These are counts of releases against the single or even prediction. The disturbance, observable and split were examined on existing data. The forecast is a mathematical consequence checked on later marks of those records. Run `python3 -IBS read.py` here to verify the [one and six](../../../phase_transport/half_rate/independent_time/price_current/resting_pair/rim/relay/README.md), [three](../../../phase_transport/half_rate/independent_time/price_current/resting_pair/rim/README.md) and [nine](../../../phase_transport/half_rate/independent_time/price_current/resting_pair/rim/probe/README.md) panels and the signed-current control.
