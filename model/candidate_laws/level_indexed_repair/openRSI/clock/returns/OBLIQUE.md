# What two falling clocks can infer without bearings

**2a and 2b · Clock and gravity calibration.** Can A predict when B will record A’s next signal, even if B takes an unknown time to register it? On the [proposed plane](RADAR.md#why-a-finite-echo-carries-the-past-pulse), yes. The two clocks can infer both registration waits, the early range, the signed separation along the pulse and the positive late slope $b$. Compare that slope with the independent prediction from [the supported source at 19](RADAR.md) on the same preparation. Reserve the next registration in **each** direction.

This is a finite implication. The [1486 payments](PACKETS.md) give a common bit and exclude particular clocks. They have no measured free pair with the required durations. The [sky comparison](../../../experiments/tidal_shape/registration/sky/README.md) offers an independent way to check the geometry with bearings.

## Measurements

A and B are free, initially at rest in the same early laboratory frame, neither exactly transverse nor exactly longitudinal to the pulse. Use direct light paths. Match each emission to its registration. Use a stable proper clock at each end, with arbitrary origins. No synchronization is required.

1. **Early** A sends twice, B sends once. The ratio of the first two registration and emission intervals converts B’s unit to A’s. In those units record registration minus emission $E_F$ from A to B and $E_R$ from B to A. These numbers include clock offsets. Repeat the reverse flight to check the conversion if possible.
2. **Late** use four distinct emissions from A to B and two from B to A. Each direction can have its own unknown nonnegative proper wait from arrival to registration. Require it constant in that direction across both windows. There is no constraint on the time between receiving and deciding to send a separate signal.
3. A [matched pair of intervals](MATCH5.md) can save one late flight. Check every inferred flight for future direction and membership in its window, including the registration. Check initial rest, free motion, direct propagation and clock calibration independently. Use compatible ranges of parameters under timing errors. A nearly transverse or longitudinal pair can give a poorly conditioned inverse even when the exact answer is unique.

## Why the two offsets matter

Write $L$ for the early separation, $z$ for B’s signed displacement along the pulse from A, and $\ell^2=L^2-z^2$. Set A’s initial longitudinal coordinate to zero. In the [conformal chart](RADAR.md#why-a-finite-echo-carries-the-past-pulse) let $Q'=F^{-2}$ with $Q(u)=u$ early. The free equations give $v_i=Q(u)+2z_i$, where $z_A=0$ and $z_B=z$. The clock that reads $t+c_i$ early reads **$Q(u)+z_i+c_i$** throughout. On the linear tail $Q=T+W$ with $W=-1/(bF)<0$. Thus the clocks read $\alpha+W$ and $\beta+W$ with
$$
 \beta-\alpha=z+c_B-c_A .
$$
The extra $z$ is essential. Matching early and late offsets as if the pulse crossed both laboratories at the same clock reading would give the wrong signed separation.

For a forward flight from $W=a$ to $W=w$ the null condition is
$$
 (w-a)(w-a+2z)=b^2\ell^2 a w .
$$
Set
$$
 \gamma=1+b^2\ell^2/2,\qquad h=z/(\gamma+1),\qquad p^2=2z^2/(\gamma+1).
$$
With $X=a-h,\ Y=w+h$, the equation is
$$
 X^2+Y^2-2\gamma XY=p^2,\qquad
 Y=f(X)=\gamma X+\sqrt{(\gamma^2-1)X^2+p^2}.
$$
At $w=a$ the null polynomial is negative, so the larger root is the future one. Reverse flights replace $z,h$ by $-z,-h$. In the common clock unit each measured emission and registration $(x,y)$ therefore satisfies $y=D+f(x-C)$.

| Direction | $C$ | $D$ | Early difference |
|---|---|---|---|
| F | $\alpha+h$ | $\beta-h+d_F$ | $L+c_B-c_A+d_F$ |
| R | $\beta-h$ | $\alpha+h+d_R$ | $L+c_A-c_B+d_R$ |

## Inverting the six late measurements

Fit the four forward pairs by solving the linear system
$$
 x^2+y^2-2\gamma xy+A x+B y+N=0 .
$$
Then $A=-2C+2\gamma D,\ B=-2D+2\gamma C$ give the forward centres, and $p^2=C^2+D^2-2\gamma CD-N$. Require $\gamma>1,\ p^2>0$.

**Why four distinct sends suffice.** Write $\gamma=\cosh\eta$, $\eta>0$, and $K=p/\sinh\eta$. Then $X=K\sinh t,\ Y=K\sinh(t+\eta)$. Since $X+Y=a+w<0$, every $r=e^t$ lies below $e^{-\eta/2}$. The columns $1,x,y,xy$ span the same functions as $1,r,r^{-1},e^\eta r^2+e^{-\eta}r^{-2}$. Multiply a proposed dependence by $r^2$. A nonzero polynomial of degree at most three cannot vanish on all four values. A quartic would require their product to be $e^{-2\eta}$, strictly above their possible product. This proves invertibility.

For the two reverse pairs in increasing order of emission put
$$
 S=\gamma^2-1,\quad \Delta=x_2-x_1,\quad j=(y_2-y_1)/\Delta-\gamma,\quad
 m=\sqrt{\big[p^2/(S-j^2)+\Delta^2/4\big]/S}.
$$
Require $j^2<S$. With bars denoting the two means, the reverse centres are
$$
 C_R=\bar x-jm,\qquad D_R=\bar y-\gamma jm-Sm .
$$
Indeed the two square roots in $f$ have mean $Sm$ and difference $j\Delta$ by squaring. Check the unsquared readings. Uniqueness follows because $f$ is strictly convex, so a chord of fixed horizontal length has strictly increasing rise.

## What the two observers can agree on

The late centres alone give $d_F=D_F-C_R$ and $d_R=D_R-C_F$. Put $P_i=E_i-(D_i-C_i)$. The table gives $P_F=L-(\gamma-1)h$ and $P_R=L+(\gamma-1)h$. Thus
$$
 L=(P_F+P_R)/2,\qquad h=\frac{P_R-P_F}{2(\gamma-1)},\qquad
 z=(\gamma+1)h,\qquad b^2=\frac{2(\gamma-1)}{L^2-z^2}.
$$
Require $L>|z|$ and **check** $2z^2=(\gamma+1)p^2$. The next predicted registration is $D_i+f(x-C_i)$. Changing origins only translates the corresponding readings.

**Control.** An extra wait of $\epsilon$ on both early directions adds $\epsilon$ to the inferred range. It leaves the signed separation check and every late registration unchanged, and imitates a smaller slope. A separate early range or a measurement of the sum of early waits breaks this ambiguity. The slope needs only stability of that sum since $|z|$ already follows from the late conic. The sign uses the difference too. A relative clock offset jump between windows can also corrupt the sign while preserving the sum. Ordinary relative motion in a flat late patch can reproduce the late conic. The source interpretation needs independent evidence across the pulse.

## What A can do alone

With immediate reflection at B, A measures midpoint $M$ and half round trip $D$ on A’s clock. The two A events are the two roots for the same B event. Their mean and difference give, with $M_*=\alpha+h$ and $\lambda=1-\gamma^{-2}$,
$$
 M-M_*=\gamma(w+h),\qquad D^2=\lambda(M-M_*)^2+p^2 .
$$
The midpoint is below $M_*$ since both A dates have negative W for $h\ge0$ and $w+h<0$ for $h<0$. Three echoes with distinct midpoints fix this quadratic. Its minimum is extrapolated. For another send at $x$, set $m=x-M_*$. Predict
$$
 D=\frac{\lambda m+\sqrt{\lambda m^2+(1-\lambda)p^2}}{1-\lambda},
 \qquad x_{\rm return}=x+2D .
$$
Check the fitted window. A separate early range gives $b$ and $|z|$. A’s times alone leave the sign undetermined.

**A fixed turnaround is consequential.** With B waiting $d>0$, put $H=\gamma d/2,\ c=d/(2\gamma)$. Each B event has an associated pair of prompt A dates. The two midpoints are $C-H,C+H$ for some $C$, with $C$ now their mean and half intervals $\rho_\pm=\sqrt{\lambda(C\pm H-M_*)^2+p^2}$. The actual echo uses the first send and last return, so $D=H+(\rho_++\rho_-)/2$ and $M=C+(\rho_+-\rho_-)/2$. Subtract and add the squared radii to eliminate $C$ and obtain
$$
 [(D-c)^2-\lambda(M-M_*)^2][(D-H)^2-\lambda H^2]=p^2(D-c)^2 .
$$
Since $D>H>c$, simply subtracting $c$ from the half interval fails whenever $p>0$. For a transverse pair $p=0$ use [the interval ratio](RADAR.md). For longitudinal separation $\gamma=1$ the constant prompt range cannot determine $b$.

Run **python3 -IBS oblique.py**. The [exact examples](oblique.py) vary clock units, both signs and unequal waits. They check 72 reserved registrations, 18 reserved echoes, the delay identity and the common early delay control. These are generated timing examples, separate from the [archived records](PACKETS.md).
