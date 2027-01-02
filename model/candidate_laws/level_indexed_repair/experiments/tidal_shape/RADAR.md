# Four echoes in place of an angular survey

**2b · OW-26 and OW-27 · Conditional theorem.** A compares two paths out and back to each of two stationary shells. The four intervals on A's clock can replace both registered azimuths in [the one-ray test](ONE_RAY.md). For a new launch A predicts where on the outer shell the ray arrives. This leaves the angular survey available for a check. No clock conversion between shells is needed.

## Match the returns

Keep the smooth static spherical description, positive $F,N$, radial and tangential null convergence $H,e\le0$ throughout the band, and the notation $R_A=N_A=1$, $R_C=c$, $R_B=b$, $1<c<b$. Use light speed one. Require independent areal radius ratios. Each time below is a duration at A in units of A's own areal radius divided by light speed. For instance, a guided light pulse once around A's stationary great circle would take $2\pi$ units. Using this to set the scale requires an independent check of the path, speed and delays.

A launches a radial signal and another at local sine $s>0$. For each launch take a return from C and a return from B. Use identified, direct null paths with no radial turn before the intended shell. Require retroreflection in the stationary frame, retracing each path. The oblique return can hit a different station on each shell than the radial one. For the longer trip C must transmit the original path unchanged. Use a passive split or repeat the same preparation. Label the launches, reflection sites and returns separately. Exclude a relay, a wrong return and a path resetting its direction at C.

Write $T_X(s)$ for the corrected round trip to shell X. Set $D_X=T_X(s)-T_X(0)$ and form
$$
 L_1=D_C/s^2,\qquad L_2=(D_B-D_C)/s^2.
$$
A common return delay per shell cancels in its difference. Bound any remaining differential delay, including waiting at launch and all visits to C. If the errors in the two differences are at most $d_C,d_B$, the contributions to the two $L_i$ errors are at most $d_C/s^2$ and $(d_B+d_C)/s^2$. Include clock drift, scale error and the uncertainty in $s$ separately. Very small launches cost timing precision.

## Local calibration without a shared protractor

A stationary observer O and a radially moving visitor V sample the same three phase slopes at one event. Use the outward radial pilot $+$, inward radial pilot $-$ and outgoing oblique ray $q$. Form $P_i=\omega_i(V)/\omega_i(O)$. The [two-pilot comparison](README.md#what-the-observers-write-down) extends to
$$
 P_\pm=g\gamma(1\mp v),\qquad P_q=g\gamma(1-v\cos\theta),
 \qquad \cos\theta=\frac{P_+ + P_- - 2P_q}{P_- - P_+}.
$$
The local relative clock gain $g$ cancels. No numerical speed is required. Require a resolved nonzero radial speed, matched pilots, longitudinal alignment and one common gain within each instrument. A transverse visitor can confuse direction with speed. This test measures phase slopes on the observers' own clocks, independently of the travel intervals.

Use this comparison at A to obtain $s=\sin\theta_A$ and at the oblique hits on C and B for $s_i$. As in ONE_RAY, the impact parameter gives $W_i=(s_i/s)^2$ for $W=N^2/R^2$. Alternatively, if stationary light circuits are available at all three shells, compare prompt radial returns to duplicates delayed by one complete local great-circle lap before retracing the radial path. The difference at A is $2\pi R_i/N_i$ by the stationary interval ratio. Dividing by A's own lap gives $1/\sqrt{W_i}$. This replaces both remote direction tests with extra timings on A's clock. It requires matched paths, controlled guide delays and a known lap count.

## Why the same bound works

Put $h=N/F$, $d\nu=dR/R^2$. For the oblique path the null equation gives half the round trip as
$$
 T_X(s)/2=\int_1^{R_X}\frac{h}{W\sqrt{1-s^2 W}}\,d\nu .
$$
Subtract the radial trip. On $I_1=[1,c]$, $I_2=[c,b]$ the measured numbers are exactly
$$
 L_i=\int_{I_i}h\,\psi(s^2W)\,d\nu,\qquad
 \psi(x)=\frac{2}{\sqrt{1-x}(1+\sqrt{1-x})}.
$$
Fit the same $W_*=a/R^2+d/R^3+q$ from the three $W_i$, with $h_*=\sqrt a$. Require $a>0$ and $0<W_*<1/s^2$. Compare both $L_i$ with the integrals using $h_*,W_*$. Apply the [one-ray contraction test](ONE_RAY.md#test-a-reference-profile) using these new $L_i$ and the following adjusted lower bound.

Indeed $\psi\ge1$, so the bound $U=\max(1,W_B+(L_1+L_2)^2)$ still applies. Require $\chi=\sqrt{1-s^2U}>0$. For $t=\sqrt{1-x},u=\sqrt{1-y}$ both at least $\chi$,
$$
 \frac{|\psi(y)-\psi(x)|}{\psi(x)}
 = |x-y|\frac{1+t+u}{(t+u)u(1+u)}
 \le\frac{|x-y|}{\chi^2}.
$$
Here $\chi(1+t+u)\le(t+u)(1/2+\chi)$. Use **$\chi_{\rm radar}=\chi(1+\chi)/2$ in place of $\chi$ throughout the one-ray test**. Then $1\le\psi\le1/\chi_{\rm radar}$ and the relative error bound still holds since $\chi_{\rm radar}\le\chi$. These are the only two estimates on the kernel that enter the [proof](ONE_RAY.md#why-these-readings-suffice). Thus exact matches force the fitted profile whenever the adjusted contraction is below one. For the [finite-error version](ONE_RAY.md#how-much-error-can-the-comparison-tolerate) form $U$ with the enlarged upper sum as before, then use the same adjustment. Keep the original angular kernel for a held sweep.

## A numerical example and a waiting control

Take $c=4/3$, $b=2$, $W_C=343/576$, $W_B=181/648$. At A use $(P_+,P_-,P_q)=(1/2,2,(5-3\cdot1599/1601)/4)$ times any common positive gain, giving $s=80/1601$. The fitted profile has $h_*=10/9$, $M_*=19/200$ and $\lambda_*=0$. Use its exact predicted returns as synthetic data. The [rational check](radar.py) encloses $D_C$ between 0.00069460669 and 0.00069460670, and $D_B-D_C$ between 0.00069413508 and 0.00069413509. With $z=1/R$ it integrates the first six terms of $\psi(s^2 W_*)$ exactly. Here $W_*\le1$ and every omitted coefficient is in $(0,1]$, giving a geometric tail.

The contraction is below 0.382. The predicted initial inward areal acceleration on a geodesic probe's own clock at C is $171/3200$. For another launch at sine $1/2$, the predicted sweep to B is between 0.30218310 and 0.30218311 radians. A straight ray sweeps less than 0.271. The squared stationary pulse spacing ratio B to A, $b^2W_B=181/162$, follows from the endpoint readings alone. It checks the timing convention.

**Try to hide a different fall.** Keep $N$ and the radii, replace $F$ by $F_*/\beta$ with $\beta=3/2$. Then $h=\beta h_*$, $Z=Z_*/\beta$, $H=0$, $e=\beta^{-2}-1<0$. The local direction tests and all ratios of free shell travel times survive. Every trip takes $\beta$ times as long and the acceleration at C falls to $19/800$. Adding $(\beta-1)D_X^*$ of waiting to each radial return alone restores both target differences. The absolute radial trips would fail a separately calibrated prompt-return check. This is why the differential delays and A's local time scale both matter.

Run **python3 -IBS radar.py**. The reference-law records have yet to establish these paths, station geometry, sign hypotheses or calibrations. The [independent source comparison](DISPLACED.md) remains necessary to predict the strength from measured energy.
