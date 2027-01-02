# Can one observer predict an echo from three directions?

**2b · OW-27 · conditional on the [free trajectories in the 1486 plane reconstruction](../../../../openRSI/clock/returns/RADAR.md).** A watches B’s direction change against a transported frame. Three directions dated on A’s own clock predict a fourth direction at a specified later reading. One calibration echo then predicts the return date of another, provided B repeats the same turnaround. B need never transmit a timestamp. There is no supplied distance, longitudinal alignment, propagation orientation or known turnaround in this comparison.

A needs a stable local clock and a calibrated sky. To find the axis without being told it, A needs a second moving direction as described below. The archive identifies neither these bearings nor the free motion and direct signals needed here. These tests concern a model of what A could record. The late interval in this construction is flat. Its readings alone would also admit ordinary inertial motion. Linking the change to the earlier source requires observations across the pulse.

Two independent checks address that link. [A’s source readings](PULSE.md) bound the fitted date even if the pulse shape is unknown. When A is observer 8, [two return deadlines](LIMIT.md) impose a second bound on that date in units of the gap between two receipts on 8’s clock.

In [a different comparison on opening 1486](clocks/README.md), two sponsors change
the order of equal grants. The resulting records constrain the durations of seven
runs under a specified motion model and test a minimum energy clock at 8.
A calibrated period at 19 remains an independent input.

## What A fits

Use the [null and bearing equations](BEARING.md#the-direction-as-seen-by-a) for two initially comoving free stations. In units with light speed one, write $L>0$ for their early transverse separation, $d$ for their signed longitudinal separation and $b>0$ for the late slope. First take $d\ne0$. A measures unit directions toward B. In the plane containing the longitudinal axis and B, write $k=\ell_x/(1+\ell_z)$ with positive transverse direction toward B. Let $\tau$ be A’s local reading and $T$ an unknown additive reference on that same clock. Define

$$
 x=bL,\qquad C=\frac{2d}{x},\qquad
 g_x(k)=\frac{k-x}{k(k-x)-1}.
$$

Eliminating B’s emission time gives a relation between A’s direction and date,

$$
 \boxed{\tau=T+Cg_x(k)}.
$$

Indeed $W_A=\tau-T$ and $W_B$ at emission satisfy $W_A/W_B=1-x/k$. The null equation gives $W_A=C(k-x)/D$ and $W_B=Ck/D$, with $D=k(k-x)-1$. Require $k>x>0$, $W_B<W_A<0$, and both events inside the fitted linear interval. For example if $F\ge1$, then $bW_B\ge-1$. A positive solution of the ratio equation alone is insufficient.

## Why the fit is unique

Order three distinct observations by $k_1<k_2<k_3$, keeping each associated date. Then $g_x'(k)=-[1+(k-x)^2]/D^2$. All three $D$ must have the same sign, opposite that of $C$. The sign of $\tau_1-\tau_2$ thus determines which interval to test.

| Dates | Candidate interval for $x$ |
|---|---|
| $\tau_1>\tau_2>\tau_3$ | $\max(0,k_3-1/k_3)<x<k_1$ |
| $\tau_1<\tau_2<\tau_3$ | $0<x<k_1-1/k_1$ |

Reject any other order. On a nonempty candidate interval solve

$$
 \frac{\tau_1-\tau_2}{\tau_2-\tau_3}
 = R(x)=\frac{g_x(k_1)-g_x(k_2)}{g_x(k_2)-g_x(k_3)} .
$$

**The right side increases strictly.** Write $y=k-x$ and $w=-g_x'(k)>0$. Direct differentiation gives

$$
 \partial_x\ln w=\frac{2(2k-x)}{D(1+y^2)},\qquad
 \partial_k\partial_x\ln w=
 -\frac{2[x^2+2+y^2(3k^2+2ky+y^2)]}{D^2(1+y^2)^2}<0 .
$$

Each difference of $g$ is an integral of $w$. The logarithmic derivative of the first integral is a weighted average of $\partial_x\ln w$ over the lower interval. It exceeds the corresponding average over the upper interval. This proves the claim and allows bracketing. If the ratio is outside the attained range, reject the account.

**Finding the axis.** Two distinct late bearings to B span its plane with the axis. Two to another partner in a different such plane give their common line in A’s transported frame. Its orientation can also be tested. Reversing it replaces $k$ by $1/k$ and inverts the ordered ratio. If both orientations have candidate intervals, the observations must be strictly on one side of $k=1$, since one orientation requires every $k>1$. In that case both intervals extend to zero. At zero, $g_0(1/k)=-g_0(k)$, so the limits of the ratios are reciprocals. Both fits would need ratios strictly above these limits, which is impossible. The argument requires distinct planes and stable angular references. Nearly parallel planes or unresolved changes can leave several descriptions within error.

## The withheld readings

Recover $C=(\tau_1-\tau_2)/(g_x(k_1)-g_x(k_2))$, then $T=\tau_1-Cg_x(k_1)$ and $d=Cx/2$. An arbitrary shift of A’s clock changes only $T$. A rescaling changes $C,d,T$ and intervals together.

1. **A fourth direction.** At a new reception date set $p=(\tau-T)/C$. The positive root of $y^2+(x-1/p)y-1=0$ gives $k=x+y$. The components are $\ell_x=2k/(1+k^2)$ and $\ell_z=(1-k^2)/(1+k^2)$. A can check this relation at any further reception in the window. A clock at B or a schedule of emission times is unnecessary.
2. **A second echo.** Subtract $T$ from A’s dates. For send $S$, B receives at the unique future root $V>S$ of $(V-S)(V-S+2d)=x^2SV$. For return $Z$ the previous issue at B is the past root $U<Z$ of $(Z-U)(Z-U-2d)=x^2ZU$. The first echo determines $h=U-V\ge0$. For the next send compute $V_2$, put $U_2=V_2+h$ and solve the second equation for the future $Z_2$. Require positive future null increments on both legs and full window coverage, including $S<\min(0,2d)$ and $U<\min(0,-2d)$ for finite negative future roots. The predicted date is $T+Z_2$. A varying wait can change the answer.

**Where the pulse enters.** The late data determine $x,C,d$ but leave $b$ and $L$ separately ambiguous. If A also has an early bearing $e$ in the same frame before the pulse, $d/L=e_z/e_x$ and hence $b=2(e_z/e_x)/C$. Compare it in common units with [21 and 38’s estimate](../../../../openRSI/clock/returns/TAIL_METER.md) or [the integrated source at 19](../../../../openRSI/clock/returns/RADAR.md#the-independent-source-prediction). A common clock origin is unnecessary. If the two late directions are exactly equal, the [transverse test](BEARING.md) applies under its hypotheses instead. In finite precision retain every tilt, orientation and scale compatible with the measured intervals before reporting a prediction.

Run `python3 -IBS track.py` for [124 constructed tilted examples](track.py) with both signs of $d$. The direction fits use rational arithmetic on a bracket containing these fixtures. The later echoes are checked to absolute error below $10^{-58}$ in the example units with a changed-wait control. Run `python3 -IBS bearing.py` for 128 transverse fits and 256 offset controls. None of these examples is a measured angle or physical duration from the settlement.
