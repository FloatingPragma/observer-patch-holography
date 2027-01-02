# Two trials predict a release at the other station

**2a and 2b · OW-26 and OW-27.** With two preparations of a stationary spherical band, **only one observer needs to measure a tangent turn** on each trial. A second observer measures the direction of a shared oblique ray. Together they can predict the clock comparison and the second observer's release without a clock formula. The price of removing one optical station's turn from the [single-trial test](RAY_CHOICE.md) is a relation between the two preparations. A control below reverses the predicted fall when that relation fails.

[Exact checks](two_sights.py) · [Records and apparatus](SEVEN.md) · [Separate timing test on this preparation](RELAY_DATES.md)

## The measurements

Use supported observers A and B on both trials. In each [static spherical vacuum description](../../../experiments/tidal_shape/BAND.md) write $F^2=1-2M/r-\lambda r^2>0$, $M\ge0$, $d\ell=dr/F$ and $h=F/r$. Use local light speed one. Compare matched frames. Keep $t=r_B/r_A$ and $x=\lambda r_A^2$ fixed between trials. This allows a change of overall length scale. Write $m=M/r_A$ separately on each trial. Neither an absolute mass nor the radial order is required.

1. A measures [the initial turn P](TANGENT.md#measurements-still-required) of a tangential light launch using its local survey of h. Form $C=3-2P$.
2. Both observe the same freely travelling oblique ray. Measure absolute sines relative to their local radial lines and form $s=\sin\theta_B/\sin\theta_A>0$, $q=s^2$. Check the path is accessible.
3. Reserve B's tangent launch, independent clock comparison and release from rest. In particular the target $J_B/h_A^2$ is the initial inward fractional areal acceleration at B divided by the squared spreading measured at A, in matched units. B can also test $J_B/h_B^2$ locally.

## What forces the prediction?

Let $k=F_B/F_A$ be the predicted ratio of B's to A's durations for the same stationary interval. The [bearing law](BEARINGS.md) gives $s=k/t$. The turns give $F_A^2 C=1-3x$. Subtracting the lapse equations yields

$$
 F_A^2(t^3 q-1)=(t-1)(1-x(1+t+t^2)).
$$

Thus if the two readings of C are distinct, q is affine in C with a known form for its intercept,

$$
 \boxed{\frac{q_0 C_2-q_2 C_0}{C_2-C_0}=t^{-3}},\qquad k_i=t\sqrt{q_i}.
$$

Reject a nonpositive intercept. Propagate the measurement intervals through the formula and require separation of the C readings from each other and from zero. At $t=1$ require $q=1$ on both trials. The rates and turns coincide between stations on each trial and $J_B/h_B^2=1-P_A$. Separating m from x then needs further data.

For $t\ne1$ set $H=(t^3q-1)/C$. Recover the following quantities separately in each trial,

$$
 x=\frac{H-t+1}{3H-t^3+1},\qquad
 F_A^2=(1-3x)/C,\qquad m=(1-x-F_A^2)/2 .
$$

The denominator in x is $-(t-1)^2(t+2)/(1-3x)$. Check the original hypotheses, including positivity along the route. The reserved readings are

$$
 P_B=\frac{1-3m/t}{F_A^2 t^2 q},\qquad
 \frac{J_B}{h_A^2}=\frac{m/t^3-x}{F_A^2}=q(1-P_B).
$$

These are effective predictions for motion and propagation. Testing the source independently and deriving the strength of gravity from it remain separate requirements.

## A prediction using 3's receipt 28

Use A at 19 and B at 40 on bounded Level 202 opening 1486, command, route and shift zero, thresholds 113 and 118, within intake priority. On [seven archived settings](SEVEN_PLAN.md) the [mark arriving at 3](news.py) after receipt 28 plus 15 gives R, the number of receipts per purchase at 40. Observer 19 receives 198 each time. Both priorities give R equal to 150, 147 or 144. Only these labels and count checks use the archive.

Use rows 1 and 4 for calibration. Reserve row 2. If the [proposed relative rate comparison](WHOLE_HOLD.md) holds, $k_i^2/k_0^2=R_i/150$. This concerns ratios alone. Then $q_1$ must be the midpoint of $q_0,q_2$ and so must $C_1$ of $C_0,C_2$, provided the q values differ. This predicts **both** optical inputs on the middle trial. All other rows test pooling at the same R.

**Synthetic control.** Take $(C_0,q_0)=(3/2,5/16)$ and $(C_2,q_2)=(7/5,3/10)$. The intercept gives $t=2$ and the inversion gives $x=0$. At R equal to 147 the predicted pair is $(29/20,49/160)$. Keep all three pairs but allow x to vary, choosing $t=3/2$ instead. Both descriptions have nonnegative mass and positive squared F across each band. They admit the same small oblique launch sines and the same relative changes of clock ratio.

| Middle trial | $k^2$ | $P_B$ | $J_B/h_A^2$ |
|---|---:|---:|---:|
| Fixed x | 49/40 | 89/98 | 9/320 inward |
| Varying x | 441/640 | 8020/3087 | −4933/10080 outward |

A single independent turn at B distinguishes these two accounts. Alternatively, an independently calibrated k in one trial gives $t=k/s$. With t fixed and different from one, the formulas above then give x separately on every trial with nonzero C. This removes the common-x premise for those predictions. No such physical launch or release appears in the archive.

## A simpler test at the relay

Take A at 19 and B at 8. The [proportional weights](PAID_REPORT.md#why-all-eight-clocks-are-constrained) predict constant k across preparations, even allowing one common rescaling per preparation. This assumes their transfer to matched intervals. With different C readings the intercept gives $k^2=1/t$ and $s=k^3$. In particular the [wait U at 8 and gap T at 19](RATE_LIMITS.md#every-one-of-the-103-returns) must satisfy $(5U/(2T))^3<s$ under the indicated timing premises in the same units. For nearly constant rates the affine relation gives
$|k_0^2-1/t|=|k_0^2-k_2^2|\,|C_0/(C_2-C_0)|$.

If the radii differ, label the inner member A for this final comparison, so $t>1$. The subtraction forces $x=1/(1+t+t^2)$. Consequently

$$
 \frac{2P_B-3}{3-2P_A}=\frac{t(2t+1)}{t+2},\qquad
 P_B\ge\frac{1+t+t^2}{1+t}>\frac32 .
$$

Indeed $F_B^2=F_A^2/t$ and $F_A^2\le1-x$ by nonnegative mass. The **outer** observer must see outward release with $J_B/h_B^2\le-t^2/(1+t)$. Two inward releases would exclude distinct radii on this branch. Co-spherical observers remain possible and can be angularly separated.

Run **python3 -IBS two_sights.py**.
