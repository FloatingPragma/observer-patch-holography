# Can a change of length unit imitate an entropy response?

**2b · conditional gravity test.** At opening 1502, 21 and 36 measure one nonzero entropy slope followed by four zeros on the selected record algebra. In a spherical interpretation the last three bands can test their own calibration and leave the innermost band for a sign prediction. A nonflat reference permits an unknown change of the unit of length between preparations. The test below eliminates it without timing anything in the core.

## The four bands

Use the [two grants](GRANT.md) at equal independent weights and vary the probability of donor 3. Use the response of **one** effective geometry to that exposure, including the same reference for all markers. If a survey averages different geometries, verify the averaging rule and the first-order correspondence independently. A nonlinear function of pooled readings need not equal the average of its values on individual releases.

Assume a smooth static spherical reconstruction on the measured annulus, with areal radius $R$, proper radial distance $s$ and $F=dR/ds>0$. Denote $X=1/F$. The [oblique survey](OBLIQUE.md) provides dimensionless profiles using the clock of a station A at marker 3. Alternatively estimate $F$ by the [two-speed comparison](../../experiments/cut_variance/nested_sources/annular_balance/motion_and_light/TWO_SPEEDS.md) and integrate $d\log R=F\,d\xi$, where $d\xi=ds/R$. Independent correspondences must attach the five contact cuts to ordered markers. Neither construction uses contact depth as radius.

Write $\delta$ for the exposure derivative, $L=R_3$ for the inner length, $r=R/L$ and $\alpha=\delta\log L$. Use $r$ and $\xi$ reconstructed separately within each preparation. On a band $i$ with labelled endpoints $a,b$ write $[z]_a^b=z_b-z_a$. Measure
$$
 W_i=\frac{V_b-V_a}{4\pi L^3}=\int_a^b r^3\,d\xi,\quad
 U_i=\delta W_i-[r^2 X\,\delta r]_a^b,\quad
 K_i=3W_i-[r^3 X]_a^b.
$$
All quantities on the right come from the surveyed band and relative radii. If a normalized areal grid is used, keep $r$ fixed in taking the derivative, interpolating to the reference boundaries from the measured profiles. Then the endpoint correction in $U_i$ is zero. Keep it on a moving marker grid.

## The volume correction

The area and volume of a ball obey $A=4\pi R^2$ and $dV=4\pi R^2 X\,dR$ on the reference. Therefore the loss of area corrected to fixed volume is $\beta=-\delta A+(2F/R)\delta V$. This is the geometrical variation used in [the source-ball theorem](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L3426-L3470). The following subtraction works for any regular static spherical reference,

$$
 G_i=\frac{[R X\beta]_a^b}{8\pi L^3}
    = U_i+K_i\alpha
    = \int_{r_a}^{r_b} r^2 (\delta X)_{R}\,dr .
$$

Indeed $RX\beta/(8\pi)=\delta V/(4\pi)-R^2 X\,\delta R$. Subtract the two endpoints. Insert $V_b-V_a=4\pi L^3W_i$ and $\delta R=L(\delta r+r\alpha)$ to get the middle expression. Differentiating the shell volume at fixed physical radius in the interior gives the integral, since the endpoint terms cancel. A contribution below the first marker cancels exactly. Thus a merely moving marker cannot supply the signal. Integration by parts gives $K_i=-\int r^3(dX/dr)\,dr$.

This geometrical identity assumes no Einstein equation. On a de Sitter reference $F^2=1-\kappa R^2$, $\kappa>0$, inside the horizon, every $K_i<0$. On a flat reference every $K_i=0$ and the expression reduces to the [flat spatial turn](RING.md). For other geometries measure $K_i$ directly. The [causal-diamond first law](https://arxiv.org/abs/1812.01596) does not by itself identify any particular journal entropy with the physical entropy of these balls.

## Held predictions

The additional physical premise is $s_j=\eta_j\beta_j$ at each marker, with finite positive gains. For the [original shared records](GRANT.md) the measured derivatives are $s_3=\ln2$ and $s_4=\cdots=s_7=0$. For the same releases with the additional bystander reports all five vanish. Hence, numbering the bands from 0 through 3,

$$
 G_0=-\frac{\ln 2}{8\pi L^2 F_3\eta_3}<0,\qquad
 G_1=G_2=G_3=0
$$
for the original partition. The enlarged partition requires $G_0=0$ too.

* With some outer $K_j\ne0$, use $\alpha=-U_j/K_j$. Require the other two outer readings to agree. At the inner band test $U_0-K_0 U_j/K_j<0$ against zero. For a de Sitter reference this predicts $K_jU_0-K_0U_j>0$. One can also hold out the radius change read on a separately transferred length unit.
* With all outer $K_j=0$, each outer $U_j$ must vanish. When $K_0=0$ the inner test is simply the sign of $U_0$. When $K_0\ne0$ an independent drift bound is necessary. The two inner predictions otherwise admit different $\alpha$.

Multiple compatible calibrations are sufficient. This test asks only whether one change of scale works for every band on this preparation.

## A control for a compact source and a changed background

Assume now the constant-curvature reference above, allowing the flat limit. Introduce the geometric mass length $m=R(1-F^2)/2$, so $(\delta X)_R=X^3(\delta m)_R/R$. A compact change inside marker 3 that contributes a constant $\delta m$ on the surveyed exterior and a uniform curvature variation contribute terms proportional to $1$ and $R^3$ in $\delta m$. Define

$$
 P_i=\int_{r_a}^{r_b}rX^3\,dr,\quad
 z_i=\frac{\int_{r_a}^{r_b}r^4X^3\,dr}{P_i},\qquad
 y_i=U_i/P_i .
$$

The $z_i$ strictly increase as weighted means of $r^3$. Here $K_i=-\kappa L^2 P_i z_i$. Thus the compact change, uniform curvature variation and scale drift together give **a straight line** in $(z_i,y_i)$. Fit that line to bands 1 and 2. Withhold bands 0 and 3. The original entropy prediction has a negative residual on 0, zero on 3. A purely compact change plus either uniform contribution cannot produce that pattern. A distributed source can. This comparison allows such nuisance terms additively in the residual test. The exact zero-band test above assumes they are already accounted for. A dimensional source mass needs a separate coupling and stress interpretation.

## Resolution and scope

Bound $F$ away from zero. Enclose $r,F,W_i$ using instrument errors and variation inside each sampled interval. For example, $\int r^3d\xi$ lies between sums of cubed radius bounds times the corresponding positive width bounds. At an endpoint $d\log r/d\xi$ can be estimated by an adjacent secant of width $w$ with error at most $w\sup |dF/d\xi|/2$ plus the measurement error in the secant. A centred exposure difference of half-width $d$ adds the two reading errors divided by $2d$ and $d^2\sup |f'''|/6$ for a smooth reading $f$. If $|s_j-\eta_j\beta_j|\le e_j$ include the sum of $r_j X_j e_j/(8\pi L^2\eta_j)$ over the two endpoints of each band. Intersect the resulting allowed intervals for $\alpha$. Do not divide by an interval containing zero. For the line test propagate the same intervals and require a positive separation of the two fitted abscissae. With unbounded errors or unresolved signs no distinction follows.

[Replay](shape.py) checks 81 rational examples with moving markers, three spatial profiles, unknown length changes and either sign or zero. Two curved grids test compact and uniform contributions and a failed outer prediction. These are controls on the implication. Only the journal side of the test has been measured on 1502. Identified stationary markers, free trajectories, accurate clocks and a physical entropy-to-area relation on those preparations remain open. Run `python3 -IBS shape.py` here.
