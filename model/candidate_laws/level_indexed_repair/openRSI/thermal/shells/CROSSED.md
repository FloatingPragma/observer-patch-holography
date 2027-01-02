# What can eight observers infer from one purchase?

**2a and 2b · OW-26 and OW-27 · bounded Level 202 opening 1486.** All eight observers can recover the same two totals using their own delivered reports at clearance. A conditional clock test gives exactly **two** possible answers on four stations. The duration ratios stay fixed, or they vary as the square roots of count ratios. Five purchases then rule out every fixed additive price of signed payments as a varying mass in the stationary description. Neither timing nor gravitating energy was supplied by the counts.

[Plan](CROSSED_PLAN.md) · [Books](crossed.json.gz) · [Local reports](crossed_reports.json.gz) · [Two later tests](crossed_extra.json.gz) · [Exact checks](crossed.py) · [Acquisition](acquire_crossed.py)

Run **python3 -IBS crossed.py** for the archived comparison. With the simulator environment, **python -B acquire_crossed.py** repeats the two traversal orders at each intake priority and checks all four archives. These are deterministic controls on the same preparations.

## One reading per observer

Start from first clearance, command, shift and route zero, thresholds 113 and 118. On fresh copies grant one batch to $(3,10,8,23)$ and clear. The [full turns](CYCLES.md) allow 1,327 distinct endpoint pairs at budget 1040. For turns $s,t$ at 3 and 10, $u=(3L+R)/8,\ v=(L+3R)/8$ at 21 and 38, grant balances are

$$
(3s-t-L,\ 3t-s-R,\ 8L/3-u-s,\ 8R/3-v-t).
$$

Their sum is $s+t+7(L+R)/6$. Nonnegative first two entries imply $L+R\le624$. Enumerate positive multiples of three for L and R with $3L+R$ divisible by eight. The fixed sum and four inequalities give the interval for s. Use its lower midpoint. The [last-door argument](CYCLES.md#why-104-works) applies to these full turns as well. Native records check stock, door return and each directed count. We used the balances to design this menu.

**Withhold the endpoint books.** At 3 count receipts from 8. This gives L because 8 also pays 19 once a turn. At 10 count receipts from 23 for R at 40. At 21 and 38 the observed receipts are $C=(9L+3R)/8,\ D=(3L+9R)/8$. Both priorities agree throughout.

**Withhold every other book.** Subtract the declared opening counts $(121,122)$ from the latest reports on one's own book. In a follow-up on the same cuts all six interior observers received exactly $(L-1,R-2)$. At 19 the second report fell short by at most eight. At 40 the first fell short by at most ten. Each end knows its own count. Round the other report up to the first integer congruent to minus three times the known count modulo 24. This works since both counts are multiples of three and $3L+R,L+3R$ are divisible by eight. The lag bounds are measured on this menu. A different cut or grant schedule needs a new check.

The same recovery worked on the smaller purchase in the plan and on both later tests. In order, $(L,R,C,D)$ was $(72,240,171,297)$, $(240,72,297,171)$ and $(480,288,648,504)$. The last two used grants $(0,0,442,78)$ and $(0,0,848,432)$. Each priority gives **10,640 local recoveries**. Neither knowledge of the funding nor a universal time origin enters the decoder. It still needs the opening and closing cuts.

## Which calibration could travel between stations?

Assume matched exposures at 19, 40, 21 and 38. For purchase q let each squared duration be $T_{iq}^2=g_i^2 e_q H(N_{iq})$, with fixed positive gains, arbitrary positive common rescaling per purchase and any common positive function H of that observer's receipt count. Require rank at most two for this table. For example, at fixed areal radii and common vacuum term in the [stationary spherical account](WIDE.md), squared durations on each matched interval are proportional to $F_i^2=1-\lambda r_i^2-2M_q/r_i$. This implies the rank bound. The converse need not hold. Gains and rescalings preserve rank. This test concerns whole intervals only.

**Suppose first that $H(192)\ne H(264)$.** The pairs $(192,192)$ and $(192,264)$ make the two endpoint rows independent. Hence $H(C)=pH(L)+q'H(R)$ with fixed coefficients. Write $h_j=H(24j)$. Compare $24(j,11)$ against $24(j+1,8)$ for $j=5,\ldots,11$. Their C readings match, so

$$
p(h_{j+1}-h_j)=q'(h_{11}-h_8).
$$

Neither coefficient can vanish. Thus $h_j=dj+c$, $d\ne0$, and $p=3q'$. The measured pairs $24(5,9)$ and $24(8,8)$ have C equal to 216 and 288. Subtracting their equations gives $3d=8q'd$, then substitution gives $c=0$. This fixes the entire relation without assuming a power law.

On the 1,327 pairs the equations $8H(C)=9H(L)+3H(R)$ have rational rank 168 on 170 distinct counts. The replay eliminates exactly. Reflection includes D. Two independent solutions are the count itself and the vector with values $1,-3,-3$ at $72,552,648$ and zero elsewhere. The first smaller purchase kills that second direction if the same comparison transfers.

**If $H(192)=H(264)$**, [equality propagation](CROSSED_FLAT.md) forces H constant on the same 167 counts. The three extra purchases together force a constant on all 170. Thus across the extended panel the only possibilities are constant H and $H(n)=a n$ with $a>0$. Both meet the rank test. One independent change in any duration ratio would separate them. No such duration is in these records.

## A test of the common zero

**Control suggested by Fable.** Allow separate squared responses $n+x$ and $n+y$ at 19 and 40 with $x,y>-72$. Give 21 and 38 offsets $(9x+3y)/8$ and $(3x+9y)/8$. The same two linear combinations still hold. Every pair passes the rank test. With both offsets 100 the factor 23/3 below becomes $652/172$. These offsets change predicted duration ratios. They are distinct from arbitrary choices of time origin.

Let K denote the squared ratio of 40's duration to 19's. Use the measured pairs $(192,192),(192,264),(264,192),(264,264)$ in order. With a fixed gain ratio,

$$
 A=K_2/K_1=1+72/(192+y),\qquad B=K_1/K_3=1+72/(192+x),\qquad K_4/K_1=A/B .
$$

Thus three independent clock comparisons within this family predict a fourth. A constant comparison gives $A=B=1$. Zero offsets give $A=B=11/8$.

**Two doublings test the zero directly.** The two half purchases with $(L,R)=(72,240),(240,72)$ have exact doubles in the full panel, including the funding vectors. Requiring K unchanged on doubling implies $Ly=Rx$. Both equalities together force $x=y=0$. One alone fails, for example $(x,y)=(3,10)$ passes only the first. The doubling of counts is recorded. Invariance of K is an independent test, or a consequence of the additivity hypothesis below. A constant comparison also survives both doublings. None of these exact alternatives sets a tolerance for noisy timing.

## A fifth observer can reject the proposal

On the varying branch, the [first two planned tests at 3](CROSSED_PLAN.md) give $(L,R,N_3)=(132,180,528),(168,144,477)$. All six counts are fixed up to the same scale on the original panel. The independent pairs force the third row at 3 to use $(21L+55R)/24$ in count units. The next test $(552,72,648)$ removes the exceptional direction even without the smaller purchase. The control $(72,552,288)$ would require **1328**. This rejects the joint extension to 3 on raw receipt counts.

A possible replacement uses weights $N_i$ on the four original stations, issues at 8 and 23, $N_3+G_{23}$ at 3 and $N_{10}+G_8$ at 10. Here G is net issues, distinct from Newton's constant. The last two equal $(21L+55R)/24$ and $(55L+21R)/24$, so the local reports suffice. This correction was inferred after collection. It makes the stationary ratios possible. It does not time a clock.

## What if a door has yet to return?

**Later control.** On another copy grant $(23,1017,0,0)$. A balance calculation singled out this test before [native collection](crossed_partial.json.gz). Both priorities and traversals give $(99,213,190,276)$. Although **all three doors at 38 paid 92 times each**, the doors at 8, 21, 10 and 3 have residual turns. Applying the full-turn decoder regardless gives 231 for R at 19 and 105 for L at 40. The actual totals are 213 and 99.

Even dropping monotonicity, the varying calibration fails to transfer. The original 167 already include 99, 213 and 276. Station 38 would need $(3\cdot99+9\cdot213)/8=276.75$ in the same units. No choice for the new reading at 190 repairs that equality. The full-turn control $(0,1040,0,0)$ gives $(96,216,189,279)$ and passes.

**One extra assumption forces a specific correction.** Suppose the four weights, after fixed gains, are additive under superposition of grant vectors. We mean combining funding on one fresh preparation, with no claim of adding squared elapsed times of consecutive intervals. Allow an arbitrary positive common scale on each complete purchase. The [partial-turn correction](CANCEL.md#deriving-a-count-corrected-for-partial-turns) is then the unique extension up to one overall factor.

Indeed, for the four pure grants of 1040 the endpoint pairs are $(216,96),(96,216),(552,72),(72,552)$. Append C and D by their linear formulas. An additive map on nonnegative integer grants is fixed by its four columns. Only a positive multiplier per column is unknown. The half-and-half mixtures within the first two and within the last two columns have equal endpoints, forcing equal multipliers within each pair. At $(18,962,5,55)$ the two groups contribute nonparallel vectors and their sum must have the observed direction $(99,231)$. Thus the two group multipliers agree as well. The replay checks this extension against all 1,327 complete purchases at budget 1040.

On the new purchase this gives weights $(2565/26,5547/26,19863/104,28809/104)$. The squared ratio of 40's duration to 19's, divided by that on the control, must be **7396/7695**. A constant ratio gives **1**. A reciprocal pulse comparison could distinguish them if propagation and endpoints are independently calibrated. Different grant vectors can be preparations of different systems. Additivity of these weights is a physical hypothesis still to test.

## One test for both gravity rows

Compare $(L,R)=(72,552)$ against $(552,72)$ in that order. Assume the varying calibration and the same stationary spherical band with fixed radii and $\lambda$. At 19 send two identified, freely travelling oblique light pulses on one repeatable path per setting. At 40 measure the arrival interval. Compare the arrival to emission interval ratio k and the sine ratio s of the two bearings to the local radial directions. The [optical comparison](TWO_SIGHTS.md) gives $k=F_{40}/F_{19}$ and $s=k r_{19}/r_{40}$. Thus **both k and s must decrease by a factor of 23/3**. The constant branch predicts no change. Check path access and the physical propagation of the pulses separately.

For a release from rest write $J=-\ddot r/r=M/r^3-\lambda$ on the probe's clock and $h=F/r$ for local radial spreading. At fixed station $\Delta J=\Delta M/r^3$. So the change in inward areal acceleration $r\Delta J$ scales as inverse radius squared, irrespective of the vacuum term. This uses the assumed [release equation](RELEASE.md).

There is a large test even without choosing a mass scale. Call the heavier and lighter preparations H and L here only. At each station $b_i=F_{i,L}^2/F_{i,H}^2>1$. The larger b divided by the smaller must be $529/9$ by the clock comparison. At the station with larger b,

$$
 \frac{J_H-J_L}{h_H^2}=\frac{b_i-1}{2}>\frac{260}{9},\qquad
 \frac{J_H-J_L}{h_L^2}=\frac{1-1/b_i}{2}>\frac{260}{529}.
$$

This is a dimensionless **difference** of two initial readings. It does not require either release separately to be inward. Which station and which preparation depend on the mass assignment. The records establish no free fall, light path, radius or absolute strength.

## Could each payment carry a fixed mass?

On the varying branch $L/R$ is proportional to $(r_{19}-\lambda r_{19}^3-2M)/(r_{40}-\lambda r_{40}^3-2M)$. The ratio varies, so the two constant terms differ. Equal ratios require equal M. Use just two groups of measured pairs,

* $(156,156),(312,312)$
* $(99,231),(144,336),(180,420)$.

Within groups the consecutive grant differences in the first three coordinates are $(-520,-520,520),(222,-722,67),(-200,-200,148)$. Their determinant is $-25\,525\,760$. They span the plane of changes at fixed total. A fixed affine price of the grants respecting these equalities is therefore constant throughout the 1040 panel. The same holds for any fixed additive prices of directed payment counts in common source units by [linearity of complete turns](CYCLES.md#why-104-works). This cannot give the varying masses required here. Order, carried reports, conversion from local energy and nonlinear responses remain possible.

**Two alternatives that survive.** Write $S=23L-3R,\ B=55L-3R$. For any weight $aL+bR$ above, put $M=S/B,\ \lambda=0,\ r=2(23b+3a)/(55b+3a)$ in arbitrary length units. Then

$$
 B F^2=\frac{96(aL+bR)}{23b+3a}>0.
$$

This supplies fixed gains across all eight stations. Reflect L and R and exchange a and b for the same weights with the opposite mass trend. These are algebraic controls. On the three single purchases giving 8 a grant of 0, 520 or 1040 and 23 the remainder, the change in J on the first step divided by that on the second gives **157/12 or 12/157**. A [third account](POSITIVE_SOURCE.md#sharpness-and-a-competing-account) gives 25 at the endpoints. The [longer blocks](POSITIVE_SOURCE.md) test the same algebra separately.

**A laboratory alternative at 19.** Grant $(520,520,0,0)$ then on a fresh copy $(0,0,182,858)$. Observer 19's signed books agree in full. Its first two peer reports are 121, 123 versus 121, 121. The pairs are $(156,156)$ and $(156,468)$. Suppose all mass above a fixed floor comes from S equal work units at price $F_{19}e_{19}$ each, with $e_{19}$ measured locally. In the proposed $S/B$ account this requires price proportional to $1/B$. Since $F_{19}^2$ is proportional to $L/B$, the squared ratio of local unit energies, second over first, must be **26/23**. Reflection gives **26/81**. Pricing by the signed book alone gives **1**. A passive measurement of one such unit could separate the proposals without resolving the pull. Its identification with this source, proper timing and the unfitted conversion to gravity remain open.
