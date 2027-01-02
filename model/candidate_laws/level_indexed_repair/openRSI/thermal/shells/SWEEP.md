# Two local ratios predict a clock comparison and a new bearing

**2b · OW-26 and OW-27 · conditional.** Two supported observers can compare their readings without exchanging a frequency standard. Each measures one dimensionless ratio using a local release and a local length survey. They also compare the directions of the same oblique signal. This predicts the ratio of their clock rates, the direction needed to reach a **different** target and a radar duration. The [earlier two-shape test](../../../experiments/tidal_shape/STATION.md) uses a common pilot and azimuth. Here the local radial survey replaces both inputs.

[Source and local measurements](ONE_STATION.md) · [Band assumptions](../../../experiments/tidal_shape/BAND.md) · [Exact checks and synthetic controls](sweep.py)

## Inputs and inversion

Use one stationary trial, with supported stations 1 and 2 in a connected spherical band. Assume the static vacuum description with local light speed one, areal radius R increasing outwards and

$$
 F^2=1-2M/R-\lambda R^2>0,\quad dl=dR/F.
$$

Stationary clock comparisons have lapse proportional to F. The [zero optical trace argument](../../../experiments/tidal_shape/BAND.md#how-the-span-fixes-the-missing-scalar) gives this form if its hypotheses hold throughout. No sign of $\lambda$ is assumed. Use independent local units at each station.

* Measure $h=\partial_l\log R$ by the fractional change of transverse extent per unit of local radial distance. Compare neighbouring, radially registered stationary markers. This requires a local length standard in light time.
* Measure $\Delta$ by the initial second derivative of the log radial to transverse separation ratio in a freely released, initially comoving cloud. Use the [local protocol](ONE_STATION.md#the-prediction-at-19) including controls on rotation and errors. Form $d=\Delta/(3h^2)$. Time and length unit choices cancel locally.
* For one direct oblique ray going from 1 to 2 measure $s=\sin\theta_2/\sin\theta_1$ in supported frames, relative to the outward radial. Match the ray by its records. The swept azimuth is withheld.

Since $\Delta=3M/R^3$ and $h=F/R$, $d=M/(RF^2)$. Put $r=R_2/R_1$, $n=F_2/F_1$. The [ray relation](OPTICS.md) gives $s=n/r$. For positive d,

$$
 \frac{d_1}{d_2}=rn^2,\qquad
 r^3=\frac{d_1}{d_2s^2},\qquad n^3=\frac{s d_1}{d_2}.
$$

Require $r>1$. Two identified pulses sent at 1 along the same stationary route must arrive at 2 separated by n times the emitted proper interval in matched units. Testing this prediction requires independent standards for that comparison. Counting the pulses themselves would be circular.

## Four local readings distinguish two clocks on opening 1486

Use the [two command-zero trials](COAST.md#what-is-held-fixed) at X = 312 and 728. Take the first lap, both with the same priority. Require the same radius ratio in the two stationary bands. The mass and cosmological term can differ. Neither a shared pilot nor a ray bearing enters this test. For four positive d readings form

$$
 C=\frac{d_{19,312}\,d_{40,728}}{d_{40,312}\,d_{19,728}}
 =\left(\frac{(F_{40}/F_{19})_{312}}{(F_{40}/F_{19})_{728}}\right)^2 .
$$

The radius ratio cancels in either radial order. On the [local beam test](ONE_STATION.md#why-both-predicted-readings-agree) a separate narrow beam gives the same d as $B/(6h^2\sin^2\theta)$ for nonzero obliquity. This is a local measurement at each station. The beams need not connect them.

| Clock hypothesis | Prediction for C | Allow each measured d to be 0.95 to 1.05 times its true value |
|---|---|---|
| Whole exposures last fixed local gains times square roots of receipt counts, sampling matched stationary intervals | $180^2/132^2=225/121$ | Measured ratio above 1.52 |
| [Immediate direct pulses](PILOTS.md) with equal elapsed readings on the matching local prefixes through receipt 93 and fixed directional travel per trial | Below $1.002019045^2$ | Measured ratio below 1.23 |

The replay reads the counts and reruns the prefix bound. The worst multiplicative change of C is a factor $(21/19)^2$ in either direction. The intervals are disjoint without any independence assumption. A value between them rejects both sets of hypotheses on that band. A value in one interval only clears this necessary test. The four local readings have **not** been obtained. Vanishing tides, changing radius ratios, or uncertainty in h too large to bound d would defeat this comparison.

## Three independent comparisons

Write $m=d_1$, $x=R/R_1$. The two endpoint equations fix

$$
 A=\frac{r^2-n^2}{r^2-1},\quad b=2+\frac{2}{r(r+1)},\quad
 \Omega=1/F_1^2=A+bm,\quad L=\lambda/h_1^2=\Omega-1-2m ,
$$
$$
 V(x)=F^2/F_1^2=\Omega-2m/x-Lx^2 .
$$

Check $\Omega>0$ and $V>0$ throughout. No integration constant remains for these predictions.

1. **Initial fall.** For an independent probe released at rest, let a be the initial inward acceleration relative to a supported station in local proper distance. Then $a_1/h_1=m-L$ and $a_2/h_2=d_2-L/s^2$. This follows by differentiating F along the radius. In independent units the ratio $(a_1/h_1+L)/(a_2/h_2+L/s^2)=rn^2$. In matched physical units
   $$
   \frac{a_1+\lambda/h_1}{a_2+\lambda/h_2}=nr^2.
   $$
   Indeed $F_i(a_i+\lambda/h_i)=M/R_i^2$. The mass term is inward. The total acceleration can have either sign. A physical inverse-square test would withhold these releases and check the **same** subtraction across additional stations.
2. **Radar.** Put a prompt reflector on sphere 2 on the same radial line as 1. After accounting for the turnaround, the round trip on clock 1 has $h_1T_1/2=\int_1^r dx/V(x)$. This follows from radial light travel $dl/F$ converted to proper time at 1.
3. **Direction.** For launch sine q in a registered plane, require the direct outward branch with $1-q^2V(x)/x^2>0$. Along it $\sin\theta=q\sqrt V/x$ and $d\varphi/dx=\tan\theta/(xF)$. The predicted sweep is
   $$
   \Phi(q)=q\sqrt{\Omega}\int_1^r\frac{dx}{x^2\sqrt{1-q^2 V(x)/x^2}} .
   $$
   Aim at a second, independently registered azimuth on sphere 2. Invert the strictly increasing $\Phi$ on the direct branch. A solution predicts the required launch sine and arrival sine $sq$ without fitting either bearing of this second ray. An azimuth outside its range rejects the proposed direct path.

## A direction fixed even by a lower bound

For $s<1$ compare a zero-mass fit with the **same** $r,n,h_1$, allowing its radii and $\lambda$ to change. Its $V_0=A+(1-A)x^2$ is positive. Between the stations

$$
 V-V_0=2m\left[1-1/x-\frac{x^2-1}{r(r+1)}\right]>0,
$$

since $x(x+1)<r(r+1)$. Thus the radial return is shorter in this comparison. This is a change of fitted radii, so it is **not** a Shapiro advance at fixed endpoints. At the same positive launch sine the swept azimuth is larger by a factor strictly above $\sqrt{\Omega/A}$. Hence a target reachable on both direct branches requires a smaller launch sine.

For a test independent of the size of the tide, obtain r and n by separate area and clock measurements. Use the [coverage bound](ONE_STATION.md#why-both-predicted-readings-agree) at the inner station, with $Z=G E_{\min} h_1$ in that station's units. It implies $m/\Omega\ge Z$, so $bZ<1$, $m\ge ZA/(1-bZ)$ and $\Phi/\Phi_0>1/\sqrt{1-bZ}$ for positive Z. The local tidal prediction is $\Delta_1/h_1^2\ge3ZA/(1-bZ)$. The lower bound for the normalized beam splitting $B/h_1^2$ is twice the tidal bound times $q^2$ at launch sine q. Neither prediction uses a fitted pull.

In the [1486 unequal purchases](DRIFT.md), applying this alternative at 40 would require 40 to be inner, the monitored apparatus at 10 and its required resources inside sphere 1, and the comparison band free of those sources. In particular any required relay or power supply at 23 must be covered too. Use the same trial, instrument and duration at 40 as in [the balance comparison](ONE_STATION.md#a-different-preparation-with-a-common-payer). The payment order establishes none of these locations or physical calibrations.

## Tests that can fail

Use synthetic $d_1=1/4,d_2=1/8,s=1/2$. Then $r=2,n=1$. The two corrected terms give inverse square even though the uncorrected accelerations in local h units are $1/6$ and $-5/24$. Aim at the azimuth a zero-mass observer would reach with launch sine $1/2$. The required sine is strictly between 0.408 and 0.409. The radial round trip in the form $h_1T_1/2$ is between 0.959 and 0.960, compared with 1. Equal clock rates can coexist with an angular discrepancy.

The replay bounds the angle integral by rectangles in $z=1/x$. The factor $\Omega z^2-2mz^3-L$ increases there in this example. It encloses square roots by integer arithmetic. For the radar integral it bounds the two variable terms separately. Run `python3 -IBS sweep.py` here.

The band condition matters. In that example add $(x-1)^3(2-x)^3$ to V on the band, keeping the same relation between radial distance and lapse. Both endpoint values and their first two derivatives agree. The local inputs and the sine ratio still agree for rays of the same launch sine when the sweep is withheld and the relative azimuth has yet to be measured. The radar integral strictly decreases and the sweep increases for $q=1/2$. This alternative violates the vacuum hypothesis. Endpoint measurements cannot certify it. The examples are analytic controls. Independent measurements of the source, coupling, rulers, shapes and direct rays on the reference law remain open.
