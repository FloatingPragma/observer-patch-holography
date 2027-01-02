# Two releases and two light signals

**OW-26 and OW-27 · 2a and 2b · opening 1486.** Can 19 and 40 both report weak local pulls? Can they both deliver light launched almost tangentially? The answer to each question is **no** on the clock and vacuum hypotheses below. Neither a pull for calibration nor the radial ordering is needed.

| Trial | Purchases X and Y | Sender and release station | Other station | Sender receipts | Other receipts |
|---|---|---|---|---:|---:|
| Minus | 104 and 936 | 19 | 40 | 108 | 204 |
| Plus | 936 and 104 | 40 | 19 | 108 | 204 |

Observers 8 and 23 identify the purchases from [their own payers](README.md#what-the-observers-actually-measured). Either observer can [identify the boundaries](CUTS.md) from an agreed start on the specified service menu. Keep the same command, priority, placement convention and service mode across mixes. The same ratios hold for [complementary pairs](DOUBLE.md) with twice the end counts. Choose one protocol and keep it.

## The prediction

At each indicated sender release a test body from rest. Use short round trips on the sender's proper clock to track signed radial separation, positive outward. Write g for **minus** its second derivative at release. Separately test a freely propagating light ray reaching the other radius. Let s be the sine of its launch angle to the local radial line. Match events and calibrate radial directions. Take light speed one, so that $rg$ is dimensionless for areal radius r. Without a radius calibration the angle test still applies.

**At least one trial must obey both bounds in one row.** The selected sender is the same for the release and the optical prediction.

| Selected sender | Release | Every successful ray |
|---|---|---|
| Inner | $rg>(Q-1/Q)/2=104/153$ inward | $s^2<27(Q^2-1)^2/(4Q^6)$, hence $s<0.989945$ |
| Outer | $-rg>\sqrt{Q^2-1}=\sqrt{208}/9$ outward | $s<1/Q=9/17$ |

Two successful transmissions at $s\ge0.99$ reject the joint assumptions. A missing signal alone may be a missed detector. Two releases with $|rg|\le104/153$ also reject them. An independent pulse and bearing comparison can select the trial before either release.

**What was measured.** The receipt counts are in the [native archive](records.json.gz). It contains no calibrated pulse frequency, angle or free trajectory. The earlier [nearly tangent pilot](../../phase_marks/FALL.md) specifies a different exposure. Its angle criterion is a useful target here and supplies no measurement on these trials.

**What is assumed.** Each trial has a common stationary interval. The ratio of durations measured by the two clocks equals the ratio of their lapse factors F. Each duration is a fixed station gain times the square root of that station's receipt count for that exposure. This is the [surviving power in the three-clock comparison](README.md), conditional on that family and the common fit. A power of a cumulative book need not be additive. Test the ratios independently with successive identified light pulses on a path with stable delay. For either station i, put $n=F_{\rm other}/F_i$. Use the same order in both trials even if the pulse travels the opposite way. At i's own trial n is larger by

$$
 Q=\sqrt{\frac{204/108}{108/204}}=\frac{17}{9}.
$$

Constant gains and common interval lengths cancel. The proof also works directly with a measured factor $Q>\sqrt3$ in this order. If each of the four durations differs from its clock assignment by at most 1% relative to that assignment, use $Q_{\min}=(17/9)(99/101)^2>\sqrt3$. Both release thresholds increase and the sine ceilings decrease with Q here. Even at this lower limit both ceilings are below **0.997**.

Assume two distinct fixed radii and the static spherical vacuum metric $-F^2dt^2+dr^2/F^2+r^2d\Omega^2$ with $F^2=1-2M/r-\lambda r^2>0$ throughout the band and near the stations. The cosmological term $\lambda=\Lambda/3$ is common. Each trial can have a different $M\ge0$. Require geodesic test motion, negligible disturbance and light following the same metric without relays or refraction. These are additional hypotheses of the [physical test](../../../experiments/tidal_shape/WEAK.md). For the geometric optics framework see [Perlick on gravitational lensing](https://link.springer.com/article/10.12942/lrr-2004-9).

## A wider separation

Use the [planned extreme purchases](FRONT_PLAN.md) with no shifts to 21 or 38. Put all 1,040 units at 10 in the first trial and at 3 in the second. The payment rule gives **96 and 216**, exchanged on the second trial. This is a separate finite calculation for either command, priority and starting lane. The 192 records above exclude these extremes.

If the same clock interpretation extends to those trials, $Q=9/4$. The selected trial now requires inward $rg>65/72$ and $s^2<16900/19683$ at an inner sender, or outward $-rg>\sqrt{65}/4$ and $s<4/9$ at an outer one. Two successful transmissions with local launch sines at least **0.945** would still reject the joint assumptions at 1% duration error. They would do so without measuring the source mass or choosing a radius.

## Which trial?

At either station set $k=r_{\rm other}/r_i$, $x=\lambda r_i^2$, $d=F_i^2$, $C_y=1-x(1+y+y^2)$ and $c=(k-1)C_k$. Then

$$
 k n^2=1+c/d .
$$

Swapping stations replaces c by $-c/k$. Zero is impossible since n changes. Select the station with **positive c**. On either mix, compare the two local angle sines of one identified nonradial ray. Their ratio $\sigma=s_{\rm other}/s_i=n/k$ follows from conservation of angular momentum and Killing energy. Thus $n^3/\sigma>1$ selects i and a value below one selects the other station. If the inner station is known, $n\ge1$ there already selects it. Keep both alternatives when errors straddle the decision.

From here on d refers to the selected station on its own trial, $d_0$ to that station on the other trial. Put $q=Q^2$, $h=1-x$ and $w=1-3x$. Then

$$
 0<d_0\le h,\qquad
 \frac1d=\frac q{d_0}+\frac{q-1}{c},\qquad
 r_i g=\frac{w-d}{2\sqrt d}.
$$

The first inequality uses nonnegative mass. The identity in reciprocals compares $kn^2$ twice. For the last equation a radial geodesic released at rest has initial areal acceleration $-M/r_i^2+\lambda r_i$ in its proper time. At rest the two clocks agree to first order. The signed radar coordinate is $F_i\int_{r_i}^r dr/F^2$, with local derivative $1/F_i$. Its time is the midpoint of send and return readings. Zero initial speed eliminates the other derivative terms. Hence the inward radar acceleration equals the [inward areal acceleration](DOUBLE.md) divided by $F_i$.

## Release proof

For an inner sender $k>1$, so $C_k>0$ and $w>0$. If $x\le0$, then $w\ge h\ge1$ and $d<h/q$. Substitution gives $2r_i g>\sqrt h(Q-1/Q)$.

For $x>0$ write $t=\sqrt{3x}$. Maximizing $k-1-x(k^3-1)$ over positive k gives $c\le(1-t)^2(2+t)/(3t)$ at $k=1/t$. At an inner sender $0<t<1$. Therefore

$$
 \frac{w^2}{qd}\ge\frac{w^2}{h}+(1-1/q)\frac{3t(1+t)^2}{2+t}
 >(1-t^2)^2+2t^2\ge1 .
$$

Here $q>3$ and $(1+t)^2>t(2+t)$. Thus $w/\sqrt d>Q$ and $\sqrt d<1/Q$, as required.

For an outer sender $k<1$ forces $C_k<0$ and $t>1$. The same maximum and $1/d>(q-1)/c$ give

$$
 -r_i g>\frac{t+1}{2}\sqrt{\frac{3t}{2+t}}\sqrt{q-1}>\sqrt{q-1}.
$$

## Light proof

Use $y=r/r_i$. Along a null geodesic the local sine is the conserved angular momentum divided by the conserved energy, multiplied by $F(r)/r$. A connecting ray has to satisfy

$$
 s^2 U(y)/d\le1,\quad U(y)=y^{-2}-(1-x-d)y^{-3}-x,\quad
 U(y)/d=\frac{1+(y-1)C_y/d}{y^3}
$$

at **every** intermediate radius, including the ends. At $y=k$ this gives $U(k)/d=q(1+c/d_0)/k^3>q/k^3$. For an outer sender this proves the outer restriction.

For an inner sender set $T=3(1-1/q)/2$, so $1<T<3/2$. We show that somewhere on the path $U(y)/d>q/(3T^2)$. For $k<T$ the endpoint already suffices. For $k\ge T$, evaluate at T. It suffices to prove $C_T/d>q$ because $1+q(T-1)=qT/3$. If $x\le0$, use $C_T\ge h$. If $x>0$, use $C_T\ge C_k>0$ and the reciprocal identity to get

$$
 \frac{C_T}{qd}-1
 \ge-\frac{xT(1+T)}h+\frac{2T}{3(k-1)}>0 .
$$

Indeed $h/x>k(k+1)>4(k-1)$ and $1+T<8/3$. This proves the claimed sine limit.

## Sharpness and scope

For these **two stations and two ratios** take $d_0=h$ and solve the reciprocal identity for d. Both masses are nonnegative. The endpoint lapses are positive and concavity of $F^2$ in r for $\lambda\ge0$ ensures positivity between them.

* At the inner sender take $x=0$ and $k\to\infty$. Then $d\to1/q$. The maximum of $U/d$ occurs at $3(1-d)/2\to T$ for large k and tends to $q/(3T^2)$.
* At the outer sender let $t\downarrow1$ from above and $k=1/t$. Here $d\sim c/(q-1)$ and $c=(1-t)^2(2+t)/(3t)$. The maximum occurs at k because $3(1-x-d)/2<k$. Then $U(k)/d\to q$.

The release magnitudes approach their respective lower bounds. Sines just below the corresponding critical values allow traversal to the other radius. A detector at a particular bearing can impose additional restrictions. These limits need not be attainable with more clocks, fixed gains independently known in advance or a specified source. Neither example supplies a conversion from purchases to energy. The relation between the source, proper clocks and metric remains open.

Run **python3 -IBS optics.py** here. The reader checks both orders of the archived reports, the error margin and two sequences of exact controls. The inequalities above cover the continuous parameter range.
