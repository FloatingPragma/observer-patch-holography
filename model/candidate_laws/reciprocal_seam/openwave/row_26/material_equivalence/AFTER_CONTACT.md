# Does the ring retain a source record after its contact is parked?

Observer 1597173357 opens a single material bond to the ring mouth
1597173359 before either test tag is installed. On the ordinary source
both ends carry an upper single. On the switched source the guard carries
a vacancy. The guard keeps its sharp stock on all sixteen primary birth
branches. During this preparation the other bonds are parked on both arms.
On the one open bond the common load cost contributes a phase and the odd
exchange projector gives a swap probability $\sin^2(T/2)$. At booked
exposures $0,\pi/2,\pi,2\pi$ the vacancy probabilities at the mouth are
$0,1/2,1,0$. The guard stocks of the two alternatives are orthogonal, so
tracing its record leaves exactly that mixture on the ring. All six ring
bonds are active during the subsequent release. The source contact, further
primary repairs and electric curl updates are parked during these material
flights. A separate [mid-flight repair](LIVE_REPAIR.md) opens a conversion
channel on the same pair of neighbouring stations.

The launchers at stations 1597173346 and 1597173358 have enrolled reserves
1597173441 and 1597173353 respectively. Each installs stock 5 or 6 by one
exchange. Both tags carry charge $-e$ and transfer the same electric increment
at launch. In the homogeneous ring they have equal position propagators
at every exposure. Their material generators differ by the uniform diagonal
cost $2\kappa$. Thus both probes have the same independently calibrated
motion on this circuit. [Named stations and source records](../source_force/readings.json)

## Which material coefficient do the receivers see?

Let $P$ indicate that the test tag is adjacent to the retained vacancy.
Subtract the configuration-independent cost of a separated tag and vacancy.
There are four unlike-stock bonds when the two are separated and three
when they are adjacent. Direct evaluation of the load contrasts and odd
exchange costs gives the diagonal

$$V P=\left[2\kappa(\mathrm{load}(\mathrm{tag})-1)-\tfrac12\right]P.$$

Every unlike-stock exchange has matrix element $-1/2$ with its facing
electric increment. The two tag choices give the same exchanges and
$V_6-V_5=2\kappa$. A charged tag returning to the same address after
a complete winding leaves a distinct electric record. The propagation
therefore retains the integer number of turns. With one charged tag,
moving it once around the ring changes each oriented pointer by the
same nonzero increment. Its lifted position and the vacancy address
label the full dynamical sector up to the fixed launch reference.

At full vacancy transfer, station 1597173346 prepares a coherent pair
on its bond toward 1597173358. The two orientations of the exchange
phase give $(|4\rangle\pm i|5\rangle)/\sqrt2$ in **station-index**
notation. The readout exchanges tag and upper single together with
their electric pointer on this bond. Its outcomes are $+1,-1,0$.
For the positive launch the initial derivative of the real exchange
reading is $V$. Station 5 is adjacent to the mouth and station 4 is
separated. Subtracting the conjugate launch isolates the odd part in
exposure. With $0\leq\kappa\leq16$ supplied as a search range, the
third-derivative error in the slope from exposure $s$ is bounded by
$(2\|H\|)^3s^2/6$. At $s=1/65536$ the rounded model expectations
enclose $7.9999940<\kappa<8.0000059$. This precision is for simulated
expectations recorded to $10^{-12}$, in the booked material units.

## Held arrivals and finite sampling

Rounding the midpoint of the recovered gain interval to the nearest
thousandth gives 8. This value and its uncertainty predict all six
position intervals from each localized launch at exposures $1/8$ and
$1/4$, for both probes and all three vacancy probabilities. The forward
calculation assembles the individual stock exchanges. The prediction
uses the measured adjacency cost above. A gain error $d$ changes any
predicted position probability by at most $4t d$ for the double with a
vacancy. The norm error in a degree-$n$ evolution polynomial is at most
$(t\|H\|)^{n+1}/(n+1)!$. Both errors enter the held comparison.

At exposure $1/4$, following a localized launch at 1597173346, the
probability of finding the tag at 1597173358 is 0.01538244 for both
tags in the blank ring. After full transfer it is 0.01534261 for
stock 5 and 0.00362769 for stock 6. The difference survives with the
source bond parked throughout both probe flights. The retained vacancy
and its independently measured contact cost suffice to predict it.

A separate simulated count experiment uses $2^{22}$ independent copies per
arm. At calibration exposure $1/32$ the analyzer records 3,072,477 positive,
1,120,303 negative and 1,524 outside results. Searching the full gain
interval with the bound $|\Delta\langle X\rangle|\le4t|\Delta\kappa|$
encloses its admissible gains in $[509/64,129/16]$. The four independent
position panels put the difference of the two source-induced changes
at station 1597173358 between $-0.01586$ and $-0.00785$.
For a fixed booked exposure, independent multinomial sampling and the
declared apparatus, the joint coverage exceeds 99%. The union bound uses
one $[-1,1]$ mean at tolerance $1/500$ and four $[0,1]$ frequencies
at $1/1000$ each. These counts measure composition-dependent scattering
on a prepared medium. Neither the graph separation nor the pulse exposure
specifies the proper radial range or clock of a free-fall survey.
[All counts, preparations and predictions](after-contact.json) · [Executable comparison](after_contact.py)
