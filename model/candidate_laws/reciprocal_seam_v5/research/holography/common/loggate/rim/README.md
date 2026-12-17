# Which extra clock can distinguish the area responses?

**2b · Minimal geometric test in a specified class.** In a static, spherically symmetric, conformally flat optical calibration about 1113, a clock ratio at a matched radar rim supplies the one missing area contrast once the volumes are matched. The existing named clocks and light dates allow either sign of that contrast. This is an identifiability result about the recorded comparisons. It leaves other OPH measurement laws open.

[Exact gaps](result.json) · [Rational checks](rates.py) · [Order fit](../../join/README.md) · [Exit surveys](../../contraction/README.md)

**Update.** The [occupied rim experiment](../../lapse/rim/README.md) uses clocks at 790 and 1118. The [regional comparison](../../nesting/README.md) shows that the same flag on both radii fails positive conformal growth. The ratio below is a conditional prediction for that flag alone.

## Same regions and clocks

Use the registered 19 positions from the [witness](../../join/placement.py) on v5 Level 202, job `20261216-v5-r13952-02`, manifest SHA-256 `e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`. Start with its flat realization. Short home names add 1597150000. For the two preparations centred on 1113 the following **chosen** radar radii in fitted units enclose exactly the experimental homes. The choices are witnesses, with no measured radius claimed.

| Rim $L$ | Homes enclosed | Gap $[L-w,L+w]$ free of all 19 clocks |
|---:|---|---:|
| $3/4$ | 790, 1113 | $w=1/5$ |
| $21/20$ | 790, 1113, 1118 | $w=1/25$ |

The eight-home survey centred on observer 0 has 1117 inside and the nearer 796 outside. It cannot be identified with a round ball about observer 0 in this chart. The order, load and transmission records retain their own meaning.

## Proof of freedom even at fixed volume and fixed radial distance

Set $c=1$. Consider positive, smooth, time-independent factors $\Omega(r)$ equal to 1 off one of the gaps, where $r$ is Euclidean distance from 1113. Use
$$
 ds^2=\Omega(r)^2(-dt^2+dr^2+r^2d\omega^2).
$$
These metrics preserve the entire causal order, all fitted home clock rates, and coordinate paths and reception dates of null rays between the fixed homes. The v5 gate probabilities and the load histories are unaffected because their registered operations have no metric input. There is no assumption here that the guides are null geodesics, or that a new freely moving clock traversing the gap would record an unchanged reading.

At the fixed radar rim $L$ the proper radius, proper three-volume and proper area are
$$
 R=\int_0^L\Omega\,dr,\qquad V=4\pi\int_0^L r^2\Omega^3\,dr,\qquad A=4\pi L^2\Omega(L)^2 .
$$
Radial curves minimize distance from the centre, since angular travel adds nonnegative length. Choose smooth bumps $f,g,h$ of half-width $w/10$ centred at $L,b=L-4w/5,c=L-2w/5$. Take $f(L)=1$ and $g,h$ translates of the same positive even bump of integral $I$. Put $\Omega=1+t f+u g+v h$. At zero the determinant of the derivatives of $(R,V)$ with respect to $(u,v)$ is
$$
 12\pi I^2(c^2-b^2)>0.
$$
The [exact check](result.json) gives $c^2-b^2=63/625$ and $513/15625$. By the implicit function theorem choose $u(t),v(t)$ keeping both $R=L$ and $V=4\pi L^3/3$ exactly. For sufficiently small $t$ the metric is regular and $A=4\pi L^2(1+t)^2$. Given any finite slope with respect to the primary mixture parameter $p$, take $t=\alpha(p-p_*)$. The area derivative is $8\pi L^2\alpha$ for either sign. Alternatively, enforce $R=L$ and prescribe either volume slope by the same invertible map. One can also restore proper radial distances to all more distant homes with another disjoint compensating bump just above the rim. It has no effect on the ball.

Thus the entropy and exit results alone do not force a proper-volume contraction. This counterfamily uses kinematics only. It deliberately leaves out any unverified field equation or new area-reading law. It does not assert the metrics are all solutions of a specified gravitational dynamics.

## A falsifiable conditional prediction

If the observer has an independent volume match, define $u_L$ as rim proper ticks per central proper tick over matched static light exchanges. Here $u_L=\Omega(L)$, using the central clock to assign the radar radius. The [measured entropy slope](../README.md) in the archive cell is $s=\log(4/3)$ nats per unit increase in $p=\Pr(J=1)$. With the **same coarse regional word**, common $\eta>0$, fixed $L$ and unit reference rate, geometric stationarity is exactly
$$
 \eta\frac{du_L}{dp}=-\frac{s}{8\pi L^2}.
$$
Either rim therefore predicts a slowdown. If both balls carry that word, the ratio of the two rate slopes must be **49/25** in the displayed order. This ratio eliminates the conversion. The factors above show why neither sign nor ratio is fixed by the present clocks. The ratio depends on the chosen radii. With measured radii use $(L_2/L_1)^2$. At changing radar radius use $dA/A=2(d\log L+d\log u_L)$. Without the optical-flat hypothesis one needs an independent transverse ruler, for example area distance. The radii, the clock comparison, common regional identification and volume match are inputs to verify.

For a family of smooth small geodesic balls with the OPH rest-slice calibration the [separate radius test](../../../entropy/response/README.md#2b--fixed-volume-and-fixed-radius) instead predicts $\delta V|_R=-R\,\delta S/(3\eta)$ to leading order. A fixed contact depth has not acquired that proper length calibration.
