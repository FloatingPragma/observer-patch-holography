# From the measured aperture to its direct-ray limit

Consider the [plane mark and local calibration](NOTE.md). The prediction is for the first variation per unit appointment probability **per site and count** on the weak signed mark. Keep the deterministic launch. This proof uses no continuum wave equation, preassigned rays, or fit to a time or direction reading.

## What the two-count readings converge to

Let $s=\sqrt3/2$ be the row spacing, $h=1/3$, $\kappa=18$ and $c=\sqrt2 hs$. Use the [standing spectral preparation](../../standing/NOTE.md). On growing charts keep a buffer larger than the entire observation cone, with the same exterior completion. First refine the angular and spectral quadratures for each finite cone. These are finite sums of continuous functions on compact domains. Equivalently choose a diagonal sequence with uniform errors in the sampled variance of $o(1/R)$ on the contact region. A fixed list of standing directions has no such arbitrary-range claim.

For direction $n=(\cos\theta,\sin\theta)$, let $k$ maximize $k\cdot n$ on the inner contour $\lambda(k)=3p^2/2$, with
$$
 \lambda(k)=4\sum_{\ell=1}^3\sin^2(k\cdot e_\ell/2)
$$
for the three undirected unit chart axes. Write $u=k/|k|$, $v$ its unit tangent to the circle, $g=\nabla\lambda(k)$. The contour derivative with respect to the polar angle of $k$ is
$$
 t=|k|\left(v-u\frac{v\cdot g}{u\cdot g}\right).
$$
Differentiating the contour twice gives curvature of the projected phase $b=-n\cdot k''=t^\top\nabla^2\lambda\,t/|g|$. This is strictly positive. The contour lies in the unit disk with strictly positive Hessian, as in the [horizontal calculation](../../standing/NOTE.md#from-the-local-magnetic-excess-to-both-optical-readings). The band stays away from the origin. The minimum is antipodal. With the normalized standing weight $w_p$, define
$$
 D(\theta)=\int\frac{w_p}{\pi b(p,\theta)}\,dp,\qquad d(\theta)=D(\theta)/D(0).
$$
All these functions are smooth in direction with sixfold rotational and reflection symmetry. Stationary phase at the two extrema gives a cosine of amplitude $\sqrt{2/(\pi rb)}$ with error $O(r^{-3/2})$ uniformly on the band. In the variance the doubled phase averages away by integration in $p$, since $\partial_p(k\cdot n)=3p/|g|>0$. Thus $v_B(rn)=D(\theta)/r+O(r^{-2})$. In particular the calibrated current coefficient for winding times charge difference $w$ satisfies
$$
 \chi(rn)=\frac{2ha}{r}d(\theta)+O(r^{-2}),\qquad
 a=\frac{w^4 V^{w^2}D(0)}{8h\kappa^3}.
$$
Here $V$ tends to the large-chart one-turn visibility. Uniformly $\chi=O((1+r)^{-1})$. The finite ray check in [the data](readings.json) uses every lattice face exactly on the chord, including its ends. The propagation replay uses the measured coefficient on every face of the wider slab. The angular calculation keeps the small departure from a circular profile.

## A specific scale sequence

Let $R=m^2$ with even $m$ increasing. Take a causal filter $f(n/m)/m$ with fixed $f(t)=[1-(2t/d_0-1)^2]_+^6$ on $[0,d_0]$, zero elsewhere, for positive integer $d_0$. Overall filter normalization cancels. Keep samples from launch through $\lceil 2Rs/c+(d_0+1)m\rceil$. Thus the mark is long in lattice units but short compared with the passage. At each finite $R$ use the aperture of relative half width $0<\alpha\le1/2$. Put $W(x)\propto[1-(x/\alpha)^2]_+^6$ of integral one and define
$$
 W_0=W,\qquad W_1(x)=xW(x)/\int u^2W(u)\,du .
$$
The first receiver uses the normalized weights on $i/R$, the second uses the first moment as in the replay **times $R$**. Their limits are the two integrals against $W_j$. Let
$$
 F(X)=\int_{-s}^s\frac{d(\arctan(Y/X))}{\sqrt{X^2+Y^2}}\,dY
     =\int_{-\arctan(s/X)}^{\arctan(s/X)}d(\theta)\sec\theta\,d\theta,
 \qquad I_j=\int W_j(x)F(1/2+x)\,dx .
$$
$X>0$ on the open aperture. A logarithmic endpoint singularity at $\alpha=1/2$ is integrable. Then the actual filtered estimators converge to
$$
 c\,\delta T\longrightarrow a I_0,\qquad
 R\,\delta\theta_{\rm mark}\longrightarrow a I_1 .
$$
The result is positive delay and negative transverse turn. Indeed $F$ is positive and strictly decreasing by the second representation. Shrinking $\alpha$ *after* this limit gives $I_0=F(1/2)$ and
$$
 I_1=F'(1/2)=-2\sqrt3\,d(\pi/3)=-2\sqrt3.
$$
In the last step the sixfold symmetry is exact. The integrated delay retains the small sixfold correction. The same coefficients apply with or without encounters on the terminal rows.

## Transfer through the slab

Use the transform $\sum_n b_n e^{izn}$, $\operatorname{Im}z>0$, and horizontal Fourier variable $\xi$ for the physical coordinate $i+j/2$. Put $E=2-2\cos z$. The vertical root with positive imaginary part satisfies
$$
 E=h^2[6-2\cos\xi-4\cos(\xi/2)\cos q_\xi].
$$
The inverse of $h^2 H-E$ between rows separated by $l$ is
$$
 G_\xi(l)=\frac{i\,e^{iq_\xi|l|}}{4h^2\cos(\xi/2)\sin q_\xi}.
$$
Substitution at $l=0$ gives the unit jump. At a vanishing row coupling use the continuous limit. Free evolution starts with $b_0=0$, $b_1=-hH$ applied to a row circulation. Its transformed impulse response is $-(I+E G)/h$. The summed change due to one hit anywhere is $(I+EG)\chi b/h$ with $\chi$ restricted to the slab. This follows from the forced second difference in [the point comparison](../NOTE.md#why-one-stationary-draw-suffices).

Set $B_\xi=E/[4h^3\cos(\xi/2)\sin q_\xi]$. At an interior contact on row $j$ the incident transfer is $-i B_0 e^{iq_0(j+R)}$. The onward multiplier is $iB_\xi e^{iq_\xi(R-j)}$ before horizontal inversion. The free received transfer is $-iB_0e^{2iRq_0}$. At the transmitter include the extra incident contact $-1/h$ and at the receiver the local output $1/h$. These exact terms are kept in the finite recurrence.

For inverse transformation take $z=(u+i)/m$, $|u|\le\pi m$. For bounded $u$ and bounded $\zeta=R\xi$,
$$
 q_0=zs/c+O(m^{-3}),\quad q_\xi-q_0=O(m^{-3}),\quad
 B_\xi=K z+O(m^{-3}),\qquad K=\frac{1}{2\sqrt2h^2}=\frac{s}{2hc}.
$$
This follows by expanding the dispersion relation at zero, where $|z|\ge1/m$. The coefficient $B_0$ is exactly $\tan(q_0/2)/h$. The two flight phases combine into the blank phase up to $o(1)$ uniformly in the contact row. In this limit horizontal Fourier inversion samples the aperture weight at the contact abscissa. The resulting sum converges to
$$
 \frac{1}{R}\sum_{i,j\ {\rm in\ slab}}\chi(i,j)
 W_k((i+j/2)/R-1/2)
 \ \longrightarrow\ \frac{2ha}{s} I_k,\qquad k=0,1.
$$
The density of sites is $1/s$. The $O(1/r)$ bound gives a contribution $O(\epsilon)$ from $r<\epsilon R$ after scaling, so a strong response near the centre requires no regularization. The transmitter contact term has one less factor $1/m$ but occupies one row where the aperture-weighted $\chi=O(1/R)$. The receiver contact term has the same bound. Both are $o(m^{-2})$ in the received change before inverse transformation in time.

## Bounds for taking the limit

Here are uniform bounds justifying the small-frequency expansion inside the actual receiver readings. Write $v=\operatorname{Im}q_\xi$, $\beta=2h^2\cos(\xi/2)$ and $B=2h^2$. Then $\cos z=A+\beta\cos q_\xi$ with $0\le A\le1-\beta$. For fixed $v$ this ellipse lies inside the centred ellipse of horizontal semiaxis $J=1+\beta(\cosh v-1)$ and vertical semiaxis $\sqrt{J^2-1}$. Indeed with $X=|\cos(\operatorname{Re}q_\xi)|$, bound the sum of the two normalized squares by
$$
 (1-\beta+\beta X\cosh v)^2/J^2+
 \beta^2(1-X^2)\sinh^2 v/(J^2-1).
$$
This is a concave quadratic in $X$ whose derivative at 1 is nonnegative by $\cosh v\ge J$. Its maximum is 1. Consequently
$$
 v\ge 2\operatorname{asinh}[\sinh(1/(2m))/\sqrt B]=s/(cm)+O(m^{-3}).
$$
This cancels the inverse-transform growth through the entire flight. For $\beta\ge B/2$ the denominator $|\beta\sin q_\xi|$ is bounded below by a constant times $1/m$ using $\sinh v$. Otherwise use its squared magnitude $|A+\beta-\cos z|\,|A-\beta-\cos z|$. Both real endpoints stay in a compact interior subset of $(-1,1)$ so both distances are bounded below by a constant times $1/m$. Thus $m|B_\xi|\le C(1+|u|)^2$.

Both normalized horizontal detector transforms are bounded by $C(1+|R\xi|)^{-6}$ by discrete summation by parts. Their $d\xi$ integrals in absolute value are $O(1/R)$, compensating $\sum\chi=O(R)$. The time filter has bound $C(1+|u|)^{-7}$, using that the sixth derivative of the compact polynomial extended by zero has bounded variation. These bounds dominate the product of the two transfers even with one more scaled time difference. They justify discarding high frequencies, horizontal inversion and the integral limit. On writing $t=(n-2Rs/c)/m$, the retained exponential is bounded by a constant times $e^t$ up to the final record, so the early tail is integrable with any fixed time moment.

In particular the filtered free mark times $m^2$ tends to $K f'(t)$, and the filtered signed change on aperture $k$ times $m^3$ tends to $-K(a/c)I_k f''(t)$. The latter is a pure delay of the former at this order. The differentiated blank converges with the corresponding extra factor $m$. In the centroid formula integrate $2(t-\bar t) f'f''$ by parts to get $-\int(f')^2$. The tilt follows by projection onto the derivative of the same blank. The returned time is in local comparison counts, with the declared pairing of the two stations. The proof does not promote a paired count to a gravitational proper-time standard.
