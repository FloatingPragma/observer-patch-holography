# What clock-rate variation would a stationary gravity interpretation require?

During the 97-grant source exposure, observer 5's third journal entry precedes 16's first, then 7's second, then 16's third. Observer 12's first entry is incomparable to both ends in the complete signed-ticket order. Consider a reconstruction in which these sites are stationary, every recorded comparison is causal and the two incomparable pairs are spacelike. Use the purchased work ranges as proper spatial distances throughout the exposure. The independent bids measured them on the later cleared preparation. Transferring them to the earlier exposure is a premise. [Signed order witness and clock assignments](CAUSAL.md) · [Measured ranges](GLUED.md)

In a static description with spatial length element $ds_h$, let a stationary proper clock advance by $N(x)dt$ for a positive lapse $N$. A constant factor in the coordinate $t$ is arbitrary. Light travel time is the shortest optical length $\int ds_h/N$ in units with light speed one. Denote the optical distance by $\rho$. The recorded chain requires at least $\rho(5,16)+2\rho(7,16)$ in coordinate duration. The two spacelike comparisons through 12 require strictly less than $\rho(5,12)+\rho(12,16)$. These are constraints on a candidate description of the observer journals.

Write $L=d(5,16)+2d(7,16)$ and $U=d(5,12)+d(12,16)$ for the work distances. Every optical distance lies between $d/N_{\max}$ and $d/N_{\min}$ when those bounds hold throughout the reconstructed spatial domain. Hence a necessary condition is $N_{\max}/N_{\min}>L/U$. Equivalently, if one constant conversion would put every relevant optical distance within fractional error $e$ of the work distances, then $e>(L-U)/(L+U)$. An absolute error in the same normalized units must somewhere exceed $(L-U)/5$.

| Bid | Lapse ratio must exceed | Relative error floor for one conversion | Absolute error floor |
| ---: | ---: | ---: | ---: |
| 6 | 1.3376 | 14.44% | 0.1416 |
| 12 | 1.3557 | 15.10% | 0.1385 |
| 24 | 1.4112 | 17.05% | 0.1552 |

The [second witness](CAUSAL.md) uses actual earned receipts at 5, 12 and 25, with an incomparable receipt at 16. It replaces L by $2d(5,12)+d(5,25)$ and U by $d(5,16)+d(16,25)$. These credits alone require a lapse ratio above 1.1817, 1.2055 and 1.1419 on the respective work rulers.

These are necessary reconstruction bounds on this preparation. A clock at one of the nine priced homes need never see the extremum; it can occur on a connecting path. The bounds therefore identify neither a pair of home clocks with these rate ratios nor a measured time dilation at an individual receiver. The [range calculation](lapse.py) uses outward rational enclosures. The [event comparison](causal.py) checks the independent order premise.

A uniform scale factor cannot repair this particular discrepancy for comoving receivers. In a spacetime description $-N(t)^2dt^2+a(t)^2 ds_h^2$, using conformal time $d\eta=N(t)dt/a(t)$ gives the same causal comparisons as the unit static ruler $h$. If the measured ranges at one common epoch are proportional to $h$ distances, that proportionality also cancels. Moving receivers, varying optical geometry, and timelike pairs with no observed causal chain remain distinct possibilities. A paid journal advances on the observer's local events; converting it to proper duration requires a separate comparison.

### Can a spatial ruler and a different signal ruler coexist?

Suppose an observer account supplies a positive symmetric optical distance for each pair, with strict triangle inequalities. The spatial work distances have the same two properties. The [chamber construction](GLUED.md) can realize both entire tables with every named clock at the same local lapse. Choose chamber inradius ε small enough that subtracting 2ε from every off-diagonal entry leaves both tables positive and strictly triangular. Keep the spatial tube length $L_{ij}=d_{ij}-2ε$. Set $N=1$ throughout every chamber. On a tube, choose the positive reciprocal lapse $1/N$ as a function of axial position only, with value one at both mouths and mean $m=(\rho_{ij}-2ε)/L_{ij}$.

For an explicit continuous choice, let $a=\min(1/4,m/2)$ and $b=(m-a)/(1-a)$. Taper linearly from 1 to b on the first fraction a of the tube, hold b in the middle and taper back on the final fraction a. Its mean is m and $b>0$. A complete traversal costs at least its axial optical integral. The centre-to-centre axis attains that lower bound plus the two chamber radii. The triangle and doubling arguments therefore give exactly $d_{ij}$ for spatial length and $\rho_{ij}$ for signal travel in the same effective spacetime. The extrema of the lapse can lie inside the tubes while all nine stationary home clocks still have the same proper rate per unit chart time.

This construction tests the consistency of a proposed joint dictionary. In it the tubes and lapse are chosen to explain specified readings. Their shape and clock rates have yet to follow from the repair. [Which event windows admit a stationary optical ruler?](OPTICAL.md)
