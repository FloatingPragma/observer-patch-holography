# What can A predict from a few source measurements?

**2a and 2b · OW-27 · conditional plane test.** A free observer records a passing pulse and later sees a beacon change direction. Suppose all A knows about the pulse is a nonnegative exposure $J>0$ between clock readings $a$ and $c$. Then the [date $T$ inferred from three later directions](README.md) must satisfy

$$
 \boxed{a+1/J\ \le T\le\ c+1/J},\qquad T>c.
$$

A can test this prediction with one clock, without estimating a distance, the pulse shape or the beacon’s turnaround. T is an extrapolated intercept. A never needs to reach it. The [two recorded deadlines at 19](LIMIT.md) give a separate test when A is 8.

## What the source detector must supply

Use the [plane and free trajectories](../../../../openRSI/clock/returns/RADAR.md) throughout the experiment. Start at rest with $F=1$, $F'=0$. Take $F''\ge0$ throughout and $F'=b>0$ after the pulse, with primes here denoting derivatives in the auxiliary phase $u$. Let $\tau$ denote A’s proper time. The exposure measure is $d\nu=G_{AA}\,d\tau/2$ where $G_{AA}$ is the Einstein tensor contracted with A’s velocity twice. Its integral is $J$. The supported observer 19 measures a different contraction.

In the branch with only the calibrated null excess, zero vacuum term and independently fixed coupling $\kappa$, a detector of local excess energy density $\rho_A$ predicts $J=\kappa\int \rho_A\,d\tau/2$. Alternatively apply the [finite entropy and area bounds](../../../../openRSI/clock/returns/RADAR.md#the-independent-source-prediction) on A’s velocity. For each bin i require an independent integral interval $E_i^-\le\int_i \rho_A\,d\tau\le E_i^+$ and a residual bound $\int_i|G_{AA}-\kappa\rho_A|\,d\tau\le D_i$. Then

$$
 \max(0,(\kappa E_i^- -D_i)/2)\le J_i\le(\kappa E_i^+ +D_i)/2.
$$

Include instrument error, reference subtraction, gaps between samples and clock uncertainties. Take the union over allowed bin edges. Check nonnegativity throughout independently. Positive bin totals alone are insufficient. A pulse hidden between samples could defeat the prediction. The 1486 payments supply neither these stresses nor physical area and entropy balances, proper times, free motion or calibrated bearings. Measuring the sky first and solving for the coupling would lose the strength test.

## Derivation on A’s clock

Write $Y=1/F$. Since $du/d\tau=F^2$ and $G_{uu}=2F''/F$, we have

$$
 \dot Y=-F',\qquad \ddot Y=-F^2F''=-G_{AA}Y/2.
$$

Use only the positive branch of Y. Define $d\mu=Y\,d\nu$. Integrating twice gives $Y(\tau)=1-\int(\tau-t)_+\,d\mu(t)$. After the pulse this is the straight line $b(T-\tau)$ used in the sky fit. Hence

$$
 \int d\mu=b,\qquad m=\frac1b\int t\,d\mu(t)=T-1/b\in[a,c].
$$

In particular $b\le J=\int d\mu/Y\le b/Y(c)=1/(T-c)$. Together with the mean this proves the prediction. If an early bearing independently determines b, the chord above the convex function $1/Y$ gives the stronger check for $a<c$,

$$
 J\le b\left[1+\frac{m-a}{c-a}\left(\frac1{Y(c)}-1\right)\right].
$$

There is also a check on an early round trip with unknown nonnegative turnaround. For the fitted $x=bL$ and signed offset d the early duration must be at least $2\sqrt{L^2+d^2}\ge2\sqrt{x^2(T-c)^2+d^2}$, assuming the early pair was stationary and light speed is one.

## Several bins without a waveform

Keep independent limits on the exposure in each bin covering the entire pulse. Put each upper limit at its left edge for the earliest possible T. Put each lower limit at its right edge for the latest. Start at $T=\infty$. Each instantaneous exposure $j$ at t leaves Y continuous and decreases $\dot Y$ by $jY(t)$. Thus the intercept of the current line changes to

$$
 t+\frac{1}{j+1/(T-t)} .
$$

A zero exposure changes nothing. A zero total leaves no finite intercept. Stop if Y reaches zero. If the earliest construction fails by c, keep only $T>c$ as the lower constraint. If even the latest fails, the positive branch is impossible.

**Why these extremes suffice.** Write $N_i(t)$ for cumulative exposure in two candidate histories. If $N_1\ge N_2$ at every date, then before either first zero,

$$
 \dot Y_1Y_2-Y_1\dot Y_2
 =-\int^t Y_1Y_2\,d(N_1-N_2)\le0 .
$$

Integration by parts gives the sign since the product is positive and nonincreasing. Thus $Y_1/Y_2$ cannot increase from one. The first zero of 1 comes no later than that of 2, extending the final lines only for this calculation. The edge placements bound every allowed cumulative history. They attain the limits when admissible as impulses. Narrow smooth exposures approach the same bounds while Y stays positive, since the change in Y over a bin of width h is at most h times the total exposure. Additional restrictions on pulse shape can tighten the bounds.

**Replay.** Run `python3 -IBS focus.py`. The [exact tests](focus.py) cover 729 constructed profiles in three bins, including both extremes. Two exposures of $1/4$ at 0 and 1 give $b=7/16$ and $T=19/7$ inside $[2,3]$. The tilted sky fits recover that date with either sign of the offset. Changing the exposures to $1/2$ and $-1/4$ gives $T=7/3$ even though the positive total alone would predict at least 4. This is the control for the sign assumption.
