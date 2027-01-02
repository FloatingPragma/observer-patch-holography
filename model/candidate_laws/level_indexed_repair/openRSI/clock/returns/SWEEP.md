# How a flight can time the source even when the receiver waits

**2a and 2b · OW-26 and OW-27 calibration · Level 202, opening 1486.** At 19 measure a signal's emission time x and frequency. At 8 preserve its frequency at first light, even if registration comes later. Match the same signal and form the ratio r of received to emitted frequency. In the [supported plane comparison](RECEIVER.md#an-optical-comparison-without-even-a-constant-late-wait), these ratios have two uses. The early-to-late change determines a directional flight increment. Across the change the ratios also measure a weighted source history that can be compared with an independent stress record at 19.

The [six sets of payments](RECEIVER.md#which-payments-to-time) occur on all 992 settings. On 19 to 8 take an early issue from 1 and 2, estimate the late slope from 193 and 194 and reserve **195**. Keep the [marked receipt at 19](PACKETS.md) on the same preparation. The books supply the identities. First-light instruments, clock durations, support, direct light, a common frequency standard and the source identification are extra premises. Keep weak probes from changing the preparation. Check the windows independently. A frequency measured on a later retransmission could change the result.

## An exact comparison with two first-arrival readings

Use $S'=1/F$ and $u=U(x)$ on 19, absorbing its clock origin in S. Let F start at one and finish on a linear tail with $F'=b>0$. For a directed link with increment $\delta=L+Z_{\rm send}-Z_{\rm receive}$ write
$$
 T(x)=S(U(x)+\delta),\qquad
 r(x)=\frac{F(U(x)+\delta)}{F(U(x))},\qquad T'(x)=1/r(x).
$$
T is the phase of arrival expressed in the sender's units and origin. The receiver has its own additive origin. On the tail $r(x)-1=b\delta/F(U(x))$. If two late ratios exceed one then
$$
 b=\frac{\log[(r_1-1)/(r_2-1)]}{x_2-x_1},
 \qquad r_3=1+(r_2-1)e^{-b(x_3-x_2)}.
$$
All supported directions seeing the same tail must agree on b in common units. Two late ratios equal to one imply $\delta=0$ on that direction if b is independently positive. An entirely flat history leaves the optical scale unresolved by frequency.

Choose $x_0$ with the whole flight in the flat window and $x_1$ with the whole flight on the tail. Then $T(x_0)-x_0=\delta$ and $T(x_1)-x_1=\log r_1/b$ by integration of $1/F$. A single proper interval J at 8 between **first arrivals** gives
$$
 \boxed{\delta=x_1-x_0-J+\log r_1/b.}
$$
No emitter or receiver phase origin enters. A registration interval in place of J biases this estimate by minus the change of registration wait. Recover the link length and signed longitudinal difference by the half sum and half difference of opposite increments. The angle between two links still matters for a straight range through 8.

## Only frequencies preserved at first light

Suppose no arrival date survives. Observe r on a sweep of identified emissions from $x_0$ to $x_1$. Use the same tail estimate. The identity $T'=1/r$ gives
$$
 \delta=\frac{\log r_1}{b}+\int_{x_0}^{x_1}g(x)\,dx,\qquad g=1-1/r.
$$
This needs no pilot normalization or assumption of equal waits, including between repetitions. With registration dates available, subtract $\int dx/r$ from the recorded time between registrations to recover the **change** of wait. A constant missed delay survives this difference.

**Finite sampling.** Assume $0\le F'\le b$ and $F'$ nondecreasing, as for the nonnegative source branch. Then $r\ge1$ and
$$
 g'=\frac{F'(U+\delta)-rF'(U)}{r^2},\qquad
 -b/4\le g'\le b .
$$
The lower bound uses $(r-1)/r^2\le1/4$. On a gap of duration h put $a=b/4$, $\Delta=g_{\rm right}-g_{\rm left}$. Reject $\Delta$ outside $[-ah,bh]$. The trapezoidal integral has absolute error at most
$$
 \frac{(\Delta+ah)(bh-\Delta)}{2(a+b)}\ \le\ \frac{5b h^2}{32}.
$$
Indeed the largest interpolant allowed by the slopes is the lesser of the lines rising from the left with slope b and running back from the right with slope $-a$. The triangle above the chord gives this area. Interchanging the slopes gives the lower bound. Intersect with $[0,h]$ and add the intervals. With data errors keep the extrema over admissible times, frequency ratios and slopes, including the tail term. A bound on sampling gaps matters even with perfect frequency readings. If late ratios are unresolved from unity the slope fit can be inconclusive.

## Reading the source from one direction

Define $q(x)=\log F(U(x))$. A single flight gives
$$
 q(T(x))-q(x)=\log r(x).
$$
An ideal sweep with $\delta>0$ determines q through the last arrival. Start with $q=0$ up to $T(x_0)$ and use the increasing map $T(x)=x+\delta-\int_{x_0}^x g$. For any later phase in the covered interval, apply the inverse map until reaching the known part, then add the log ratios forward. This takes finitely many steps on a compact interval because each inverse step subtracts exactly $\delta$ in u. The statement uses the whole frequency curve. A finite sample need not determine a unique profile.

A finite alternative uses emissions $x_0,\ldots,x_n$ on the sender's own clock, with first emission in the initial flat portion. No physical return signal is required. Estimate each mismatch $T(x_i)-x_{i+1}$ with the integral bounds above or by calibrated first-arrival intervals. Since $0\le q'\le b$,
$$
 \left|q(x_n)-\sum_{i=0}^{n-1}\log r(x_i)\right|
 \le b\sum_{i=0}^{n-1}|T(x_i)-x_{i+1}|.
$$
This follows by inserting $q(T(x_i))$ in the telescoping sum. Include frequency errors separately. A large mismatch leaves a weak test. Choose extra probe issues if needed and report them as follow-up measurements.

**Independent prediction.** For the supported [Einstein contraction at 19](RADAR.md#the-independent-source-prediction), the quantity on the left to compare with the frequency sum is
$$
 q(x_n)=\tfrac12\int_{x_0}^{x_n}(x_n-t)G_{19}(t)\,dt .
$$
Use a measured excess stress instead of G only after establishing the coupling and the balance on the same preparation. For $|G_{19}-\kappa T_{19}|\le\epsilon$ add $\epsilon(x_n-x_0)^2/4$ to the allowance plus any sampling errors. Hold out the stress measurement from the optical inference. Two pulses with the same final slope can give different weighted integrals. With the independently calibrated source moments one can also predict the late ratio $1+b\delta e^{-q(x_3)}$ at issue 195, leaving its measured value out of the fit.

There is a local control on the assumed support. In $F^{-2}(-dt_{\rm chart}^2+d\boldsymbol x^2)$ the spatial component of the four-acceleration of a stationary observer along Z is $F F'$ and the other components vanish. This follows by differentiating $F\partial_{t_{\rm chart}}$ covariantly. Its proper magnitude is $F'=q'$ on the increasing branch. Integrating a calibrated accelerometer from the flat start predicts q on that observer's clock. Free motion or an unmonitored change of support invalidates this control.

## Exact controls

The [replay](sweep.py) takes $F=1+\max(u,0)$ with $S(0)=0$, a limiting impulse, and $\delta=1/2$. Emissions at $u=-1/2,0,1/2,1$ give ratios $1,3/2,4/3,5/4$. Reserve the last ratio. The first three multiply to 2, giving $q(\log 2)=\log 2$ because every arrival phase equals the next emission phase. Moving the same impulse to $S=\log(4/3)$ predicts $\log(3/2)$ there, with identical final slope. Eight equal gaps between the first two emissions already bound the increment within 0.01. Changes in wait of $1/7$ or $-1/8$ move the registration estimate outside this interval. The logarithm enclosure uses a rational series with a geometric remainder.

Run **python3 -IBS sweep.py** for these supplied controls and **python3 -IBS receiver.py --chart** for the identities and nominal windows. Neither test assigns optical readings to the archived counts.
