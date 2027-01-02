# Can both end clocks use one rule?

**2a and 2b · OW-26 and OW-27 · bounded Level 202 opening 1486.** On the [104 comparison](PRICE.md), timing observer 19 alone permits the proposed budget of 132. Include 40 on the same rule and the cost must exceed **133.7184** across both priorities. Separate rules still fit below 132. A smaller balanced purchase tests whether the same relative gain works again.

## The test

Use the [185 readings](../../phase_marks/ENCLOSED.md) at 10, with 103 units admitted there. As in [the instrument calculation](PRICE.md#uniform-entries-at-10-give-a-sharp-budget), assume equally spaced entries at 10, a closed passive instrument with certain answers and a stationary comparison. Set entry $j$ at 10 to date $j$ in that comparison. For the duration $T$ from 19's first to tenth receipt, the minimum mean excitation times $T$ in units of $\pi\hbar$ is $184T/185$.

Each leaf prices a gap by the increase in the latest opposite receipt in its payment past since clearance, taking zero before the first such receipt. Use one positive price per increase, with a free positive gain per observer and arbitrary origins. At 19 call the scaled prices for increases 0, 3 and 4 respectively $y,x,w$. At 40 use $Y,X,U$ for 0, 3 and 2. A common rule requires $r=x/y=X/Y$. Neither clock ever needs the other's exceptional price here.

The [replay](forty.py) matches every payment by directed ordinal and propagates the latest dated predecessor on each of the three clocks through all eight signed books. Each of the 144 comparisons gives the following constraints. Write $p=0$ for ordinary priority and $p=1$ for reverse. Square brackets count receipts at the ends and **entries** at 10.

| Reading | Latest opposite receipt | Required order |
|---|---:|---|
| 19[2] | 4 | before 10[49+p] |
| 19[8] | 16 | after 10[150] |
| 40[1] | 0 | after 10[2] |
| 40[7] | 2 | before 10[61−p] |
| 40[19] | 5 | after 10[159] |
| 40[22] | 8 | before 10[184] |

The full marks at 40 are six zeros, seven twos, seven fives and two eights. Thus

$$
2y+4x>101-p,\qquad 11Y+X>98+p,\qquad 2Y+X<25 .
$$

Reverse priority forces $Y>74/9$ and $r<77/74$. For a rule common to both priorities apply that ratio to ordinary priority. Since $(3+5r)/(2+4r)$ decreases,

$$
T=w+3y+5x>101\frac{3+5r}{2+4r}>\frac{61307}{456}.
$$

The cost infimum is **$1410061/10545$**. Even treating the priorities separately gives $r<79/73$ and $2y+4x>100$, hence cost above 132.18 on either one. With fixed gains across priorities, $2Y+4X<100-6Y<152/3$ also forces the gain ratio $y/Y>303/152$.

## Sharpness and control

For $0<d\le1/100$ choose

$$
Y=74/9+d,\quad X=77/9-7d,\quad U=125/9-6d,\quad
(y,x)=\frac{101+2d}{2Y+4X}(Y,X),\quad w=d .
$$

Start 19 at $49-2d$ and 40 at 5. As $d$ approaches zero these dates approach both bounds. To check all comparable dates, multiply each slack by $2Y+4X$. Each result is at most quadratic. Its three Bernstein coefficients on this interval are nonnegative, with the rightmost positive. Thus every required slack is positive for $d>0$. Other events can be inserted in order. No service date is used.

**Separate rules.** Keep the [earlier example](PRICE.md) at 19 with $w=1/10$. At 40 take $X=Y=8.3$ and $U=12.95$, starting at 5. All three clocks then pass the same order check at cost $122038/925<132$.

## A test without the energy hypothesis

On all four [balanced placements](WARNING.md) of 40 units per payer under both priorities, the marks give

$$
40[1]\prec19[2]\prec19[8]\prec40[10].
$$

Transfer the 104 prices and relative gains, allowing an overall change of unit. The inner duration is $4y+2x$ or $5y+x$. Both exceed $100(5+79/73)/(2+4\cdot79/73)>96$ by the single-priority bounds. The outer duration is $6Y+2X+U$. Since $5Y+U<59$ from 40[1,7] and $2Y+4X<154/3$, it is **below 85**. Using the raw marks on the balanced purchase changes the outer duration to $3(2Y+X)<75$.

This reverses the measured enclosure. A change of relative gain or a clock sensitive to more history remains possible. The result tests that transfer of prices. It supplies no physical time or gravitational mass. Run `python3 -IBS forty.py` here.
