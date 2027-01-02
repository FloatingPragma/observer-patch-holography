# Two pulse trains before any release

**2a and 2b · OW-26 and OW-27.** On [opening 1744](README.md) compare two oblique pulse trains from 1 at **zero** additional supply. Use the first to predict a combination of angle and redshift at the other station. If the second agrees, the two together predict a dimensionless reading on a released body at **every** tested supply, without using a fall for calibration. These are conditional consequences of the [rate comparison](PREDICTIONS.md), including its stationary and spherical assumptions. Neither train has been measured on the law.

[Exact arithmetic and controls](optics.py) · [Earlier bearing test on a different opening](../../../../../../../openRSI/thermal/shells/BEARINGS.md)

## Predict the second pulse comparison

Use the same static band, supported stations and units with $c=1$. Start from $R_i(s)^2=1+\rho_i s$ with $\rho_{32}=1/3$ and $\rho_{33}=16/65$. This is what the [power family requires](PREDICTIONS.md) on the measured repeats, or what independent rate comparisons would need to establish. Use a direct repeatable null path to each receiver. Exclude a radial path, where the sine ratio is undefined. Register the local radial lines consistently and repeat the path within each train. Changing the direction between supplies is allowed since the impact parameter cancels separately on each ray. On the two zero-supply pulses at station i let

* $T_i$ be the ratio of the reception interval to the launch interval in common proper-time units.
* $S_i$ be the ratio of the absolute sines of the angles from the radial lines, reception over launch. Measure in the local static frames.

Stationarity makes $T_i=F_i(0)/F_1(0)$. The ray constant $r\sin\theta/F$ gives

$$
x_i=\frac{T_i}{S_i}=\frac{r_i}{r_1},\qquad
Z_i=\frac{S_i}{T_i^3}=\frac{1}{x_i T_i^2}
=\frac{f_1-m_0}{f_i-m_0}.
$$

As in the [release calculation](PREDICTIONS.md), $f_i=r_i-\lambda r_i^3$. Thus $\rho_i=\chi(1-Z_i)$, with the same nonzero $\chi$ across the receivers. After the train to 32 require

$$
\boxed{65 Z_{33}=17+48 Z_{32}},\qquad
\chi=\frac{1}{3(1-Z_{32})}.
$$

In particular $Z_{32}=1$ fails, even though the measured number of postings at 32 is identical on two of the supplies. Also reject $1+\chi s\le0$ on any tested supply. If the measurement interval contains a singular value, retain all feasible alternatives.

## Determine the dimensionless gravity prediction

The distinct nonzero slopes imply that $x_{32},x_{33},1$ are pairwise different. Write

$$
U=F_1(0)^2,\quad L=\lambda r_1^2,\quad
a_i=\frac{x_iT_i^2-1}{x_i-1},\quad b_i=1+x_i+x_i^2 .
$$

Subtract the lapse equation at 1 from the equation at i multiplied by $x_i$. Dividing by $x_i-1$ gives two linear equations,

$$
a_i U+b_i L=1 .
$$

Proportional rows would have to coincide because both right sides are one. This is impossible since the b values differ for distinct positive radii. Therefore every admissible pair of trains fixes U and L uniquely. With $d=a_{32}b_{33}-a_{33}b_{32}$,

$$
U=\frac{b_{33}-b_{32}}{d},\qquad
L=\frac{a_{32}-a_{33}}{d},\qquad
\mu_s=\frac{m_s}{r_1}=1-L-\frac{U}{1+\chi s}.
$$

Reject inconsistent data, including a singular system, $U\le0$ or loss of the static band. Require nonnegative mass if included in the reconstruction. Check the sign and magnitude of L against any independent calibration of radius and cosmological constant. Check the actual optical path and the identity of the stations separately. The endpoint equations alone cannot establish them.

For observer 1 arrange a local release from rest at each setting. Track areal radius on the probe's own proper time. The initial inward fractional acceleration $J_1=-\ddot r/r_1$ satisfies

$$
\boxed{r_1^2 J_1(s)=\frac{1-3L-U/(1+\chi s)}{2}} .
$$

At either other station $r_i^2 J_i(s)=\mu_s/(2x_i)-Lx_i^2$. The same calibration predicts all these readings. It also predicts $T_i(s)/T_i(0)=S_i(s)/S_i(0)=\sqrt{1+\rho_i s}$ for further stationary pulse trains. No later trial resets a gain.

## Controls and limits

For example set both zero-supply interval ratios to one. Take sine ratios $2/3,49/65$ in receiver order 32, 33. The solution has $\chi=1$, $U=1$ and $L=0$. At 1 this predicts zero on the baseline and $1/7$ on supply 2/5. A second pair with sine ratios $5/6,57/65$ instead gives $\chi=2$ and $2/9$ on 2/5. Both share every predicted **relative** clock change. The first train distinguishes them. The [reader](optics.py) also checks a decreasing mass, both signs of L and mismatched optical records. These are mathematical controls.

A measured conversion between radius and local time is needed to report an acceleration in laboratory units. Finite errors in T and S must be carried jointly through the inversion. Nearly equal radii or small d can leave large uncertainty. This argument neither supplies the pulse equipment nor turns the extra grants into independently calibrated source energy. The fixed-radius assumption, the stationary exposures and the free release remain tests. The result predicts a response within that domain and leaves the universal coupling open.
