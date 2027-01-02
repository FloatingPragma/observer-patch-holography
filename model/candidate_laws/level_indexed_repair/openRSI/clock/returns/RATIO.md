# Comparing an early echo with a later paid return

**2a and 2b · OW-27 calibration · Bounded Level 202, opening 1486.** Observer 19 can test a lower bound on the accumulated acceleration of 8 using its own proper intervals and **no clock at 21 or 8**. One local duration ratio at 21 makes the test more sensitive. Neither test assumes periodic receipts or an initially flat field.

The [selected 496 settings](CORRIDOR.md#three-transfers-through-8) give three causal paths through 8 and [three bracketed issues](MOTION.md#three-replies) at 8. The proper dates and independent direct echo below are proposed readings. The signed books establish order only. These necessary tests do not establish that all eight books admit a given calibration.

## On the clock of 19

Use the [supported plane](CORRIDOR.md#eliminate-the-other-clock) with 19 and 21 at fixed positions. Write $U'=e^q$ on 19's proper time, $q(t)=\log F(U(t))$. Assume F positive and nondecreasing throughout, q convex, as for the [nonnegative supported contraction](RADAR.md#the-independent-source-prediction). Put $t_{k-1}=-a,\ t_k=0,\ t_{k+1}=b$ with $a,b>0$. Define
$$
 x=\frac{q(b)-q(0)}b,\qquad I_x(l,r)=\int_l^r e^{xt}\,dt.
$$

Earlier, on 19's clock, date a direct light echo from 21 on $[l,r]$ with $r\le0$. It must be the same supported pair, with a prompt reflection and first return. In u units the two direct flight costs sum to $\ell=2L=U(r)-U(l)$, regardless of bearing. L here is coordinate separation in the proposed plane. No conversion of this length to an earlier flat distance is needed.

A certified lower bound $\ell\ge U(r)-U(l)$ suffices. For example, subtract from the recorded end date an upper bound on total extra time, in common proper units, for emission, turnaround and detection. With direct flights, all extra intervals are contained in the recorded span on the common phase clock. Since $U'$ is nondecreasing they cost at most the final interval of that total duration. Use a passive reflector for a test requiring no turnaround clock. An unbounded detection lag or an earlier paid relay cannot supply this lower bound.

The last two paths concatenate from 19 at 0 through 21 and back to 19 by b. Thus $\ell\le U(b)-U(0)$. By convexity $q(t)\ge q(0)+xt$ before 0 and $q(t)\le q(0)+xt$ on $[0,b]$. Therefore
$$
 \boxed{I_x(l,r)\le I_x(0,b).}
$$
An early echo longer than b requires $x>0$. Solve at equality for a lower bound, since the left side decreases and the right side increases. All durations can be divided by b, in which case the inferred slope is $bx$.

## One more reading from 21

Let $Y,X,Z$ be 21's phase dates at receipts $m-2,m,m+1$ on the same proper scale as 19. Only $\rho=(X-Y)/(Z-X)>0$ is needed from its clock. Write $d=L+z$ for the reverse flight cost, with z the signed longitudinal offset from 19 to 21. The three paths imply
$$
 U(-a)-U(Y)\ge d,\quad U(X)-U(0)\ge\ell-d,\quad U(b)-U(Z)\ge d.
$$
Thus $Y\le-a,\ 0\le X<Z\le b$ and $X=(Y+\rho Z)/(1+\rho)\le f=(\rho b-a)/(1+\rho)$. Positive separation requires $f>0$.

For an earlier echo ending by $-a$ the stronger test is
$$
 \boxed{I_x(l,r)\le I_x(0,f).}
$$
To prove it, scale the two costs down proportionally, if necessary, to total $U(r)-U(l)$. Put $M=(U(r)-U(l))/I_x(l,r)$. The ratio $U'(t)e^{-xt}$ is nonincreasing up to 0, and on $[0,b]$ it is at most $e^{q(0)}\le M$. So each scaled cost on the two later paths is at most M times the corresponding $I_x$.

For the early reverse path replace Y by $Y_*=\max(Y,l)$. Even if $Y<l$, the interval $[l,-a]$ covers the whole scaled total. The weighted mean of $U'e^{-xt}$ with weight $e^{xt}$ on $[Y_*,-a]$ is at most M, because both its endpoints are at least those of $[l,r]$ and the integrand being averaged is nonincreasing. A zero interval gives zero cost directly.

Let D be the scaled reverse cost divided by M. For $x>0$ put $H(t)=e^{xt}/x$ and let g denote the weighted geometric mean with weights $1,\rho$ normalized to sum to one. Then
$$
 H(f)=g(H(-a),H(b))\ge g(H(Y_*)+D,H(Z)+D)
 \ge H(X)+D .
$$
The last step uses homogeneity and concavity of g, hence superadditivity, and $Y_*\ge Y$. Add the forward cost divided by M, at most $H(X)-H(0)$. For $x=0$ use the weighted arithmetic mean on the dates. The bound is sharp for the three projected inequalities with affine q and $d=0$, taking $Y=-a,\ Z=b,\ X=f$ and an exact echo.

## If the plane was flat through receipt k

With $q=0$ through 0, independently measured early radar gives $\ell$ in [19's units](MOTION.md#how-to-measure-the-range-independently). The sharp test for the projected inequalities at fixed x, allowing either bearing, is
$$
 \boxed{\ell\le I_x(0,f)\quad\text{or}\quad
 \ell\le I_x((a+\ell)/\rho,b).}
$$
A reversed integration interval cannot pass. An independently certified lower bound on $\ell$ may replace it.

Indeed use the upper envelope $q(t)=x\max(t,0)$ on these paths. For fixed reverse cost d the latest allowed dates satisfy
$$
 Y\le-a-d,\qquad Z\le Z_d,\quad I_x(Z_d,b)=d,\qquad
 X\le f_d=\frac{-a-d+\rho Z_d}{1+\rho}.
$$
On $f_d\ge0$ we need $\ell\le M_d=d+I_x(0,f_d)$. Since $Z_d'=-e^{-xZ_d}$,
$$
 M_d''=\frac{x e^{xf_d}}{(1+\rho)^2}
 (1+2\rho e^{-xZ_d}-\rho e^{-2xZ_d})\ge0.
$$
The maximum is at $d=0$ or the unique $d_*$ with $f_{d_*}=0$. The latter satisfies $d_*=I_x((a+d_*)/\rho,b)$, whose right side decreases. This gives the alternatives. Conversely use $d=0$ for the first, $d=\ell$ for the second, and the latest dates in the display. If differentiability at 0 is required, the envelope gives a supremum. Round its corner on $[0,\epsilon]$ by increasing the slope continuously from zero, then scale to keep $q(b)=xb$. This approaches the envelope. Sharpness here concerns only the three inequalities.

## From either reading to acceleration

Take any certified $0\le y\le x$. Use $K_y(s,t)=\int_s^t e^{y\max(v,0)}\,dv$. With $j=67$ and N the last receipt, the [acceleration argument](MOTION.md#what-acceleration-can-change) gives
$$
 A\ge\max(0,\tfrac12\log R),\qquad
 R=\frac{K_y(t_{j+1},t_{N-1})K_{-y}(t_2,t_j)}
 {K_{-y}(t_j,t_N)K_y(t_1,t_{j+1})}.
$$
Indeed $q(t)-y\max(t,0)$ is at most its value at b through b and nondecreasing thereafter. Both dividing dates $t_j,t_{j+1}$ follow b, so replacing q by this lower slope profile can only decrease the ratio of increments. Compare A with the integrated proper acceleration magnitude on 8 between the first and last bracketed issues, including kick rapidities. This allows any initial velocity and requires no payment rate at 8.

**Examples in units of b.** Take $b=1$. Suppose just the six dates entering R satisfy $|t_i-(i-k)|\le\epsilon$. No other dates between them are fixed. The smallest R on this box takes $t_1,t_j,t_{N-1}$ as early as allowed and $t_2,t_{j+1},t_N$ as late as allowed.

| Sufficient reading | Lower y | A exceeds at $\epsilon=0$ | A exceeds at $\epsilon=1/2$ |
|---|---:|---:|---:|
| Flat through k, $a=1,\ \rho=2,\ \ell\ge0.334$ | 0.0035974 | 0.05156 | 0.00603 |
| Echo $[-1.5,-1.198]$, $a=0.75,\ \rho=1.5$ | 0.00439 | 0.07286 | 0.02738 |
| Echo $[-2.01,-1]$, no ratio at 21 | 0.00439 | 0.07286 | 0.02738 |

Run **python3 -IBS ratio.py** for the [exact arithmetic](ratio.py) on all ten $(k,N)$ groups from [motion.py](motion.py). It integrates the exponential series to degree 14 with an absolute geometric tail bound, checks controls needing each alternative separately and uses $\tfrac12\log R\ge(R-1)/(R+1)$ for $R\ge1$. With uncertain inputs use the weakest bound over compatible readings. A failure excludes the joint assumptions. It does not by itself identify the source of the field.
