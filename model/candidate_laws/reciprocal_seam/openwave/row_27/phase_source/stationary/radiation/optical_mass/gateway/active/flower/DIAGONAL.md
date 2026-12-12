# A second bearing for the same marker

The echo of the [coherent circulation](NOTE.md) is anisotropic. For a separation $(m,m)$ in axial coordinates the pitch distance is $R=\sqrt3\,m$. On this ray the two upper-band stationary points with the same longitudinal phase contribute **coherently**. Adding their intensities separately would predict a different coefficient. This calculation uses the same sequential limits, packet, real quadrature and convention for inward motion as the [horizontal proof](AXIS.md).

## Coefficient of the measured difference

Put $P=(k_1+k_2)/2$, $Q=(k_1-k_2)/2$. The strip $|P|\le\pi,\ |Q|\le\pi/2$ covers the dual torus once with Jacobian 2. Write $a=\sqrt3/2$, $\ell=z_1+z_2$, $y=z_1-z_2$ at packet offset $z$. The phase is $TP+yQ$ with $T=R/a+\ell$. Write $q_z$ for the signed radial score in the [comparison](NOTE.md). Reflection $(z_1,z_2)\mapsto(-z_2,-z_1)$ reverses $\ell$ and $q_z$ at fixed $y$. In particular $\sum_{z:y\ {\rm fixed}}q_z=0$ and $\sum_z q_z a\ell=U$.

The symbol is $\lambda=8-4\cos Q(\cos P+\cos Q)$, $\omega=2\arcsin(\sqrt\lambda/6)$ and $b=h\lambda/\sin\omega$. At positive $P$ the stationary points for the contour integral have $\lambda_Q=0$. Define $L=|\lambda_{QQ}|$ there and let $D_y$ be the sum of the transverse phase factors.

| Band | Positive $P$ | $Q$ | $\lambda$ | $L$ | $D_y$ |
|---|---|---|---|---|---|
| Lower | $(0,\pi)$ | $0$ | $4-4\cos P$ | $4(2+\cos P)$ | $1$ |
| Upper | $(\pi/2,\pi)$ | $\pm Q_0$, $\cos Q_0=-\cos P/2$ | $8+\cos^2P$ | $8\sin^2 Q_0$ | $2\cos(yQ_0)$ |

For the joint shape multiplier $M=(8-\lambda)^2$ or $2(8-\lambda)$, let $G_n$ include this multiplier. Then
$$
 \sum_z q_z\sum_{n\ge1}G_n((m,m)+z)^2
 =-\frac{U A_{30}}{R^2}+o(R^{-2}),\qquad
 A_{30}=\frac{4a}{8\pi^2}\sum_{\text{bands}}
 \int\frac{b^2 M^2}{h^2L/(2\sin\omega)}
 \frac{\sum_z q_z a\ell D_y^2}{U}\,dP .
$$
Each $q_z\ell$ is nonnegative. The bonds with nonzero projection advance $\ell$ by one when oriented toward increasing $\ell$. For $z$ with $\ell>0$, reflection of their backward endpoints into the forward row pairs each with a site at least as far from the packet centre. The real amplitude decreases with radius. This gives $q_z\ge0$ and the reverse sign at $\ell<0$. The lower band alone gives strict positivity.

## Derivation and control at critical frequencies

Use the sine Parseval density with measure $2\,dP\,dQ/(2\pi)^2$, amplitude $bM$, and $\delta(\nu-\omega)$ on the level. For fixed interior frequency the positive-$P$ contribution to this real density is
$$
 \frac{2 b M}{(2\pi)^{3/2}\sqrt{|\omega_P\omega_{QQ}|}}\,
 \frac{e^{i(PT+\sigma\pi/4)}}{\sqrt T}
 \left(D_y+\frac{i d_y}{T}+O(T^{-2})\right)
$$
with real $d_y$ and $\sigma=\operatorname{sign}(-\omega_{QQ}/\omega_P)$. This follows by stationary phase after resolving the contour for $P$ and using reflection in $Q$. Add the conjugate. The nonoscillating part of the square has no $T^{-2}$ cross term. In $\pi/2$ times its integral, $d\nu=|\omega_P|\,dP$ on each branch. Expand $1/T=a/R-a^2\ell/R^2+O(R^{-3})$. The first term cancels for each $y$ separately, and the second gives the displayed coefficient. The factor $4$ is the squared Jacobian.

Here are details justifying the expansion after the packet difference.

* At level 9 put $r=\sqrt{9-\lambda}$. The two nondegenerate maxima have $P=\pi$ modulo the torus identifications. The scaled contours about them are smooth with uniformly curved extrema and a bounded angular density, and $|d\nu|=O(r\,dr)$. In the product of contours, the packet factor vanishes identically at $r=0$, since all the longitudinal frequencies differ by multiples of $2\pi$ and the score cancels at fixed $y$. With any fixed number of angular derivatives this factor is $O(r)$. The part $Rr<1$ costs $O(R^{-3})$. For $Rr\ge1$ the first two product terms have integrated remainder bounded by $C\int_{1/R}^{r_0}r^2(Rr)^{-3}dr=O(R^{-3}\log R)$.
* At level 8 put $\delta=|8-\lambda|$, $u=\cos Q$. Resolving the contour in $Q$ gives the roots
$$
 u_\pm=(-\cos P\pm\sqrt{\cos^2P+8-\lambda})/2 .
$$
  Keep only $0<u<1$. Apart from smooth frequency factors and $M$, the positive-$P$ integral uses $\cos(PT)$ times the sum of
$$
 \frac{\cos(y\arccos u_\pm)}{\sqrt{1-u_\pm^2}\sqrt{\cos^2P+8-\lambda}} .
$$
  Below 8 one root contributes from zero to the lower branch endpoint. Above 8 both contribute from the upper branch endpoint to $\pi$. The regular endpoint extends evenly for integer $T$. The turning endpoint lies a distance comparable to $\sqrt\delta$ from $\pi$ below 8 or $\pi/2$ above 8. On scale $\sqrt\delta$ there the weight including $dP$ is a smooth factor times the inverse square root of scaled distance from the endpoint. Indeed below 8 only $1-u_+$ vanishes there and above 8 only the discriminant vanishes, with the two numerators summing evenly in its square root. At the other transition ($\pi/2$ below or $\pi$ above) the scaled weight is smooth. These statements are uniform after scaling, since the respective small denominators have simple turning zeros or are bounded away from zero in scaled variables. In the remaining dyadic annuli of width $d\gtrsim\sqrt\delta$ about these transitions, $k$ derivatives of the weight are $O(d^{-1-k})$ directly from the roots. Integration by parts on each smooth annulus gives $O((Rd)^{-k})$. Thus when $R\sqrt\delta\ge1$, after factoring out $M$, the first two endpoint terms are $O((R\sqrt\delta)^{-1/2-j})$, $j=0,1$, with remainder $O((R\sqrt\delta)^{-5/2})$. The product error integrates to $O(R^{-3})$ because $M^2=O(\delta^2)$. For $R\sqrt\delta<1$ the absolute bound $O(1+|\log\delta|)$ before multiplication by $M$ suffices.
* At zero use the acoustic estimate of [the horizontal proof](AXIS.md). Scaling by $\nu$ gives smooth convex contours, a density of order $\nu^2$, and the same stationary phase bounds with parameter $R\nu$.

After removing $R^{-1}$, the oscillating first product terms integrate against $e^{4imP}$. Their amplitudes are proportional to the integrand above with packet factor $\sum_z q_z e^{2iP\ell}D_y^2$ in place of the first moment. These functions extend with integrable derivative and vanish at all endpoints by the zero of $M$, the acoustic power, or cancellation at $P=\pi$. One integration by parts and Fourier decay make these terms $o(R^{-2})$. After removing $R^{-2}$ the oscillating second terms have integrable amplitudes by the same scaled estimates, so Fourier decay suffices. The static contributions agree pointwise with the expansion above. Extending them over the omitted endpoint strips changes the result by $o(R^{-2})$.

Finally the single-contour estimates give $\sum_n G_n^2=O(R^{-1})$ with uniformly small scaled endpoint contributions on shrinking spectral neighbourhoods. On closed regular intervals the phases $2mP(\nu)\pm n\nu$ have $P$ analytic and nonaffine. Removing small neighbourhoods of its isolated inflections gives the uniform second derivative estimate as in [the horizontal proof](AXIS.md). Hence $\sup_n|G_n|=o(R^{-1/2})$ and $\sum_n G_n^4=o(R^{-2})$. The cosine reading therefore uses exactly the same leading coefficient times its quadratic prefactor.
