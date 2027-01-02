# Two local tide readings predict the other 86

**2a and 2b · OW-26 and OW-27 · bounded opening 1486.** At the balanced purchase let 19 and 40 independently survey a local radial gradient and the changing shape of a released cloud. Form the dimensionless readings $U=d_{19}$ and $V=d_{40}$ defined below. If the [eight clocks](SCAN.md#one-power-of-the-count-for-eight-observers) fit the same stationary vacuum description across all eleven purchases, both readings must be positive and

```math
\boxed{8\max(U,V)-18\min(U,V)\ge5.}
```

Thus the two readings differ by **more than $5/8$**. This is sharp. The displayed test is also sufficient for a fit of these two readings and all eight duration records with unknown station gains. A passing pair predicts all remaining 86 local ratios, a comparison of three releases, and the relation between bearings and pulse intervals on a different link. A single station can make the predictions instead by measuring d on two purchases.

[Counts and bearings](BEARINGS.md) · [Local instruments](SWEEP.md) · [Exact replay and controls](two_readings.py) · [Release amplitudes](AMPLITUDE.md) · [Limits at intermediate grants](CANCEL.md)

## A common domain for the two tests

Use the first lap on command, route and shift zero. At $X=104j$ buy X at 3 and $1040-X$ at 10 together after clearance. Use one priority throughout and check the other separately. The signed books give $N_{19}=96+12j$, $N_{40}=216-12j$ and [six more count rows](SCAN.md#one-power-of-the-count-for-eight-observers) of the form $N_i=a_iN_{19}+b_iN_{40}$. The balanced purchase is 520.

On each purchase require the same stationary interval at all eight supported observers. For station i use a positive fixed gain $c_i$ and fixed areal radius $r_i$. Take light speed one, one common $\lambda$ and a nonnegative mass M allowed to vary by purchase. Write D for the common comparison parameter of that exposure. The assumptions are

```math
c_i\sqrt{N_i}=D F_i,\qquad F_i^2=1-2M/r_i-\lambda r_i^2>0,\qquad dl=dr/F
```

on the static spherical vacuum band. These are stronger requirements than [the four-reading test](SWEEP.md#four-local-readings-distinguish-two-clocks-on-opening-1486), which allows changes of the cosmological term and requires only a fixed radius ratio.

Use the [local shape protocol](ONE_STATION.md#the-prediction-at-19). At the station measure $h=\partial_l\log r$ by comparing neighbouring radially registered markers in local light-time units. In a freely released, initially comoving cloud measure the initial proper-time second derivative $\Delta$ of the log ratio of radial to transverse separations. Then

```math
d=\frac{\Delta}{3h^2},\qquad h=F/r,\qquad \Delta=3M/r^3,\qquad d=\frac{M}{rF^2}.
```

A local oblique beam gives the [independent alternative](SWEEP.md#four-local-readings-distinguish-two-clocks-on-opening-1486) $d=B/(6h^2\sin^2\theta)$ with the specified optical screen and initial conditions. Local time and length units cancel in d. No absolute calibration between stations is required. The comparison assumes test instruments with negligible disturbance and independently controlled survey and extrapolation errors.

## The complete set of predictions

Put $f_i=r_i-\lambda r_i^3$, $C_i=1/(r_i c_i^2)$ and form two rows at each station,

```math
K_i=N_i d_i=C_i M D^2,\qquad
L_i=N_i(1+2d_i)=C_i f_i D^2.
```

Here $N_i=L_i-2K_i$. The changing end-count ratio forces at least two masses and $f_{19}\ne f_{40}$. Comparing the constant and linear coefficients of M in $N_i/D^2$ gives $C_i=a_iC_{19}+b_iC_{40}$ and $C_i f_i=a_i C_{19}f_{19}+b_i C_{40}f_{40}$.

Define two positive numbers

```math
t=\frac{C_{40}}{C_{19}},\qquad
\rho=\frac{C_{40}f_{40}}{C_{19}f_{19}}.
```

They differ. Solving for the two rows at 19 and extending to the other stations gives, on every purchase,

```math
L_{19}=\frac{N_{40}-tN_{19}}{\rho-t},\qquad K_{19}=\frac{N_{40}-\rho N_{19}}{2(\rho-t)},
```

```math
L_i=(a_i+b_i\rho)L_{19},\qquad K_i=(a_i+b_i t)K_{19},\qquad d_i=K_i/N_i .
```

The end-count quotient $N_{40}/N_{19}$ ranges from $4/9$ to $9/4$. Thus $L_{19}\gt 0$ and $K_{19}\ge0$ hold throughout exactly when

```math
\boxed{0<t<\rho\le4/9\qquad\text{or}\qquad t>\rho\ge9/4.}
```

At every interior purchase $K_{19}\gt 0$. Zero mass is possible only at an extreme.

**Sufficiency.** For any such pair choose $\lambda=0$, normalize $r_{19}=1$ and choose the free gain at 19 so that $C_{19}=1$. Set

```math
C_i=a_i+b_i t,\qquad r_i=\frac{a_i+b_i\rho}{a_i+b_i t},\qquad
c_i^2=\frac{1}{r_i C_i},\qquad D^2=L_{19},\qquad M=K_{19}/L_{19}.
```

Then $D^2C_i(r_i-2M)=N_i\gt 0$. Every station and the whole band between them are static, every duration has the required count dependence and all d values follow. Equal radii are allowed. This constructs an exterior fit without a specified source, angular positions, absolute gains, crossing times or intermediate receipt dates.

## Choose the two input readings

**Two stations on one purchase.** At any interior purchase take $U=d_{19}\gt 0$, $V=d_{40}\gt 0$ and $w=N_{40}/N_{19}$. The only possible parameters are

```math
t=wV/U,\qquad \rho=w(1+2V)/(1+2U).
```

The second is strictly between w and t for unequal readings. Thus it suffices to check $\rho\le4/9$ or $\rho\ge9/4$. At 520 this gives the opening test. For example, take $V\gt 0$ and $U=(5+18V)/8$. The difference approaches $5/8$ as V decreases to zero. At **312** the exact alternatives are

```math
88U-270V\ge91\qquad\text{or}\qquad40V-66U\ge13.
```

For example $U=1/2,V=1/10$ passes the [bearing constraint](BEARINGS.md) on $V/U$ but fails both tests here.

**One station on two purchases.** Measure any station's d at 312 and 728. Form the positive K and L entries above. For a row Y let

```math
s(Y)=\frac{Y(728)-Y(312)}{Y(728)+Y(312)},\qquad
J(s)=\frac{13s+2}{13s-2}.
```

Then $t=J(s(L_i))$, $\rho=J(s(K_i))$. Indeed $s(L_i)=2(1+t)/(13(t-1))$ by substitution, and the same identity with $\rho$ holds for K. Reject undefined inversions or parameters outside the boxed alternatives. A passing pair suffices because the ratios determine both K and L at the inputs. They are nonproportional in every allowed fit, and $L_i-2K_i=N_i$ fixes the two scales. Two positive readings with equal slopes would give $t=\rho$ and are excluded.

## What the releases and the light train should show

At a fixed station measure the initial **inward areal acceleration** $g=M/r^2-\lambda r$ of a probe released at rest, using its proper time. As in [the local release test](TWO_FALLS.md#which-gravity-hypothesis-is-tested), the initial inward acceleration in local proper distance is instead $a=g/F$. One can use $ha=g/r$ for the contrast below. Keep a fixed station standard across purchases. The command-one source and timing hypotheses of that test play no role here.

For $Y=g$ at that station form

```math
\chi=\frac{[Y(520)-Y(312)]-[Y(728)-Y(520)]}{Y(728)-Y(312)} .
```

The same result holds for $Y=ha$, $\Delta$ or $h^2$. Each is affine in M with nonzero slope. Since $M=f_{19}K_{19}/L_{19}$ is a nonconstant ratio of affine functions, the two successive increments have the same nonzero numerator after multiplication by their respective endpoint L products. Hence

```math
\chi=s(L_i)=\frac{2(1+t)}{13(t-1)},\qquad \frac2{13}<|\chi|<\frac25 .
```

Even the single survey ratio $h_i(312)/h_i(728)$ predicts this contrast. Use $s(N_i/h_i^2)$ since $h_i^2(1+2d_i)=f_i/r_i^3$ is fixed. This ratio alone leaves the size of the tides undetermined.

For a repeatable oblique light train from 8 to 3 at 312 use the [bearing protocol](BEARINGS.md). Let A be the arrival-to-launch sine ratio divided by the cube of the received-to-emitted proper interval ratio in matched units. On positive-mass trials $Z(i\to j)=d_j/d_i$. Substitution gives

```math
A=\frac{d_3}{d_8}=\frac7{32}+\frac{25}{32}\frac{V}{U},\qquad
\chi=\frac2{13}\frac{48A+17}{48A-38},
```

where U and V refer to 312. Once A is predicted, an independently measured interval ratio predicts the bearing ratio. Changing $\rho$ at fixed t preserves A and $\chi$ but changes the absolute d readings.

## Controls and limits

* At 312 the pairs $(91/44,91/270)$ and $(13/66,13/20)$ attain the two respective bounds. The [replay](two_readings.py) constructs all 88 readings, checks recovery from each station and from each interior purchase, and compares the release contrast with the bearing prediction.
* Even all 88 readings leave the sign of a single release open. Take $t=64/171$, $\rho=4/9$. Rescale the construction with $\lambda=0$ to $f_{19}=6/7$, $f_{40}=57/56$, scaling M with length. Alternatively choose $\lambda=1/7$, $r_{19}=1$, $r_{40}=3/2$. The same f values are obtained. Every intervening f value is realized on that increasing branch. Choose each fixed gain to keep its $C_i$ unchanged between constructions. The d readings agree. On every interior purchase the release at 40 is inward in the first description and outward in the second, since $M\lt 3/7\lt (1/7)(3/2)^3$.

Run `python3 -IBS two_readings.py`. The signed records supply the count rows. They supply none of the surveys, tides, release accelerations or freely propagating light trains. No mass per purchase or gravitational coupling has been inferred.
