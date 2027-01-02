# Predict two free returns from a change of bearing

**2b · OW-27 · Conditional consequence of the [1486 radar construction](../../../../openRSI/clock/returns/RADAR.md).** Two separated observers A and B enter free fall at rest in the early flat laboratory frame. Measure B's early bearing in A's parallel frame. Later, in the increasing linear tail, receive two signals from B at different times. If the two late bearings are equal and differ from the early one by an angle $\theta$ with $0<\theta<\pi/2$, then the initial separation was transverse to the plane. For two *other* late probes emitted by A and returned by B after equal, unknown proper waits, A should measure

$$
 \boxed{\frac{\text{interval between returns}}{\text{interval between sends}}
      =\left(\frac{1-\sin\theta}{1+\sin\theta}\right)^2.}
$$

This comparison uses just A's angular readings and a ratio of intervals on A's clock. Neither an independent measurement of the length nor the slope, plane orientation or clock conversion from another laboratory enters. It needs the same free paths, direct null propagation and common plane as the radar construction. No registered contact on opening 1486 has been identified as this angular or proper-time measurement. This is an image displacement in A’s transported frame, with straight null paths in conformal coordinates. A change of the angular scale or rotation of the detector could spoil the test.

## The direction as seen by A

Keep the metric $ds^2=F(u)^{-2}(-du\,dv+dx^2+dy^2)$ and linear tail $F'=b>0$. Allow unknown initial longitudinal offset $d$ of B and transverse distance $L>0$ along $x$. A longitudinal pair alone stays on one axis and cannot produce the stated angle. Both observers have $du/ds=F^2$ and $dv/ds=1$ on their respective proper times. In the tail $W=-1/(bF)<0$ advances at unit proper rate. Write

$$
 u=u_*-\frac1{b^2 W},\qquad v_A=W_A+v_*,\qquad v_B=W_B+v_*+2d .
$$

The offset in $v$ is twice the initial longitudinal separation because initially $v=u+2Z$ and both free worldlines have the same $dv/du$. At A the orthonormal time and two relevant spatial axes are

$$
 U=F^2\partial_u+\partial_v,\quad E_z=-F^2\partial_u+\partial_v,\quad E_x=F\partial_x .
$$

They are parallel along A, by $\Gamma^u_{uu}=-2F'/F$ and $\Gamma^x_{ux}=-F'/F$. For an incoming ray B→A let $\Delta u=u_A-u_B$, $\Delta v=v_A-v_B$ and $\Delta x=-L$. Its direction **toward B** is minus its spatial momentum divided by energy. Projecting the null tangent gives

$$
 \ell_x=\frac{2F_A L}{F_A^2\Delta v+\Delta u},\qquad
 \ell_z=\frac{\Delta u-F_A^2\Delta v}{F_A^2\Delta v+\Delta u}.
$$

Put $r=W_A/W_B\in(0,1)$ and $x=bL$. The bearing and the null condition $\Delta u\,\Delta v=L^2$ give respectively

$$
 \frac{\ell_x}{1+\ell_z}=\frac{x}{1-r},\qquad
 (1-r)^2+\frac{2d}{W_B}(1-r)=x^2r .
$$

Equal bearings force equal $r$. The two differing reception dates thus require distinct $W_B$. Subtraction forces $d=0$. The early bearing was consequently $E_x$. For both late signals,

$$
 \ell_x=\frac{2\sqrt r}{1+r},\qquad
 \ell_z=-\frac{1-r}{1+r},\qquad 2\tan\theta=bL.
$$

With $d=0$ either future null leg multiplies W by $r$. A fixed turnaround adds a constant between the multiplications. When the [finite window](../../../../openRSI/clock/returns/RADAR.md#why-a-finite-echo-carries-the-past-pulse) permits both returns, the two reserved echoes thus have ratio $r^2$ as claimed. Conversely, the time ratio fixes the angular shift. The two independent determinations can be compared with $bL$ from the [21–38 timing inference](../../../../openRSI/clock/returns/TAIL_METER.md) and a separate early range.

The inferred plane direction is $(\cos\theta\, e-\ell)/\sin\theta$, for early and late unit bearings $e$ and $\ell$ in A’s transported frame. Another transverse partner must recover the same direction. For moving directions the [tilted-pair calculation](README.md) uses three late bearings.

## Controls and limits

* With two equally distant, initially opposite transverse partners and immediate simultaneous sky observations, their angular separation $\phi=\pi-2\theta$ gives the same prediction $\tan^4(\phi/4)$. This version assumes transverse alignment and matched lengths but needs no rotation comparison across epochs.
* Distinct proper waits separated by $\Delta h$ change the return interval by $r\Delta h$. A reversal of the sign of the longitudinal tilt also fails the resolved vector prediction when the beam direction is independently known.
* Equality of measured bearings within finite error does not prove exact transversality. For $k=\ell_x/(1+\ell_z)$ the equations imply $2d/W_A=x[k-1/(k-x)]$. Two apparent bearings therefore constrain
  $$
  2|d|\,|1/W_{A1}-1/W_{A2}|=x|k_1-k_2|\left(1+\frac{1}{(k_1-x)(k_2-x)}\right).
  $$
  Poorly separated measurements or unbounded scale uncertainty require retaining tilted alternatives. A gyroscope, independently stable proper intervals, verified free motion, optical identification and source linkage are outstanding. An intervening impulse can change an image with no gravitational interpretation.

Run `python3 -IBS bearing.py` for exact controls, including nonzero longitudinal offsets and unequal waits. They test the conditional geometry, separately from the recorded events used to propose it.
