# An observer's numbered outlet selects a different statistical reference

When observer 33 counts a tick only upon paying through its own door 0, its tick samples **21 of the 54 recurrent closing settings**. Changing who funds the purchases changes the frequencies of those 21 settings. The interior record entropy and an independently measured optical cut area can both increase while the optical volume and the tick frequency stay fixed. The result repeats using 33's other outlet as its clock. One allowed change of funding gives an area decrease instead. [Registered comparison](PLAN.md) · [Exact replay](read.py)

### What is measured at a tick?

Each of 0, 7, 33 and 65 starts with one resident. Each new grant comes from a payer selected independently of the current setting with probabilities $\lambda_u>0$. Every payer permutes the 54 recurrent settings, so their stationary distribution at ordinary purchase closures is uniform for all these mixtures. Let $M_u(t)$ be one if the paid transition arriving in setting $t$ from its unique predecessor under payer $u$ ends at the selected outlet of 33, zero otherwise. The signed first-purchase records give $\sum_t M_u(t)=(9,3,21,3)$ in payer order $(0,7,33,65)$ for either outlet. The closing-setting distribution **at the marks**, and the expected number of these marks per ordinary purchase, are therefore

$$
\mu_\lambda(t)=\frac{\sum_u\lambda_u M_u(t)}
                      {\sum_{u,z}\lambda_u M_u(z)},\qquad
r_\lambda=\frac{\sum_{u,z}\lambda_u M_u(z)}{54}.
$$

The marked issue is the terminal payment on that flight. The earlier six-grant return books establish the actual previous doors where an interior observer had no new issue. The measured regional register consists of the last paid doors at 0 and 7, with entropy $H$ in nats. For each marked closure, four separate next purchases measure which of the six numbered external outlets is paid. Their conditional rows $p_s$ give four points $x_s=p_s$. The squared distance $\sum_o(p_{so}-p_{to})^2$ is obtainable from same-outlet coincidence frequencies in independent draws from the respective rows. Define $V$ as the tetrahedron volume of these four points. The midpoint cut separating $\{0,7\}$ from $\{33,65\}$ has area $A=\|(x_0-x_7)\wedge(x_{33}-x_{65})\|/4$. [Two-purchase census](../books.json.gz) · [Uninterrupted six-grant controls](../cycles.json.gz) · [Outlet and cut conventions](../ray_map/geometry/README.md)

At equal payer weights, $r=1/6$ and $H=1.888542554$ on both clocks. The raw probability geometry is nondegenerate on each. The exact Gram calculations give $(V^2,A^2)=(155513/39182082048,1121/124416)$ on door 0 and $(40217/9795520512,571/746496)$ on door 1. Ordinary purchase closures without the terminal-outlet selection had a flat raw tetrahedron at the uniform reference. Doubling the relative weight of payer 0 leaves both mark rates at $1/6$ while lowering $H$ to **1.803404705**. The next-payment tables at these two mixtures were also recovered on a single continuing native bank, with 144 or 225 actual ticks per outlet on the two calendars. [Continuing-bank control](continuous/README.md)

### Hold optical volume fixed and change who pays

All derivatives below start at equal donor weights. One unit of donor-weight change adds one unit of probability across the increasing payers and removes one from the decreasing payers. The reader evaluates the exact rational gradients of $V^2$ and $A^2$ in all three independent donor-weight coordinates. Since both quantities are positive, a zero volume-squared slope here means $V'=0$.

| Clock and constraint in addition to $V'=0$ | $H'$ | $A'$ |
|---|---:|---:|
| Door 0, payer 7 weight fixed | +0.156841 | −0.000583 |
| Door 0, payer 0 weight fixed | +0.841395 | +0.051913 |
| Door 0, mark frequency fixed | +0.297986 | +0.026588 |
| Door 1, mark frequency fixed | +0.488471 | +0.016748 |
| Door 0, cut area fixed | −0.164570 | exactly 0 |
| Door 1, cut area fixed | +0.007989 | exactly 0 |

On the first direction a positive area coefficient of about 269 would cancel the entropy slope. On the second and the two fixed-frequency directions every positive coefficient gives a strictly positive residual. For each clock the volume and area gradients are independent, so a locally exact curve of donor probabilities with both $V$ and $A$ fixed exists in the direction tabulated. The entropy changes along that curve. A common donor direction also preserves **both** clocks' volumes to first order. It gives $H'=-0.165821$ on both clocks and $A'=-0.00009439$ and $-0.00602491$, respectively.

**A finite comparison with both volume and clock frequency fixed.** Give the four payers probabilities $(0.247,\,0.25+w,\,0.251,\,0.252-w)$. The mark frequency remains exactly $1/6$. For each of the two clocks a different compensating $w$ returns its volume to the original value. The reader brackets each root by exact rational determinant comparisons. The following entropy and area changes are rounded.

| Clock | Compensating $w$ | Change in $H$ | Change in $A$ |
|---|---:|---:|---:|
| Door 0 | −0.003029249769 | +0.001793690134 | +0.000160364337 |
| Door 1 | +0.001173542058 | +0.001461121595 | +0.000050361969 |

These are conditional predictions from the complete signed census. The donor weights are supplied operating choices. The finite brackets give a prediction for a mixture inside each interval, while the continuing-bank control directly realizes the two simpler donor ratios above. Signed payments select the closing settings, and their measured frequencies determine the entropy. The result distinguishes this optical area from a universal entropy-balancing area on these preparations. Identifying a proper-volume region, its full physical entropy and its gravitational area response requires independent evidence.

Run `python3 -IBS read.py` for both clocks, all four archived seed/priority panels, the exact tangents, rigorous entropy sign checks and finite root bounds.

### Two local frequencies give the regional entropy

On either of 33’s two marked outlets, observer 0 counts the fraction $a$ of occasions when its last paid door was 1. Observer 7 independently counts the fraction $b$ when its last paid door was 2, using the same marked occasions. For the tested reference, those two readings determine the **entire** joint distribution of their doors across arbitrary positive state-independent funding mixtures. In row order 0’s door and column order 7’s door it is

$$
\begin{pmatrix}
x & x & b-a/3 \\
a/2 & a/2 & 0 \\
a/3 & a/3 & a/3
\end{pmatrix},
\qquad x=(1-b-5a/3)/2 .
$$

The identities hold separately within each of the four measured donor components. The clock selects a mixture of those components, and the reconstruction is affine in their two measured frequencies. The forbidden pair in the second row and third column tests the prediction against independent doors, which would assign that pair probability $ab$. No donor label is needed when applying the calibrated decoder. This result uses the reachable stationary reference and the specified marked ensemble. An arbitrarily biased opening requires its own test.

In the [single continuing history](continuous/README.md), 0 and 7 recorded $(a,b)=(1/6,1/3)$ at equal funding and $(2/15,1/3)$ under doubled centre funding. Both 33 clocks gave the same answer. The joint entropy fell from 1.888543 to 1.803405 nats. The part common to the two records, measured by mutual information, fell from 0.077633 to 0.059962 nats. Using each equal-funding event probability $p_0$ as an independent reference, its information score is $-\ln p_0$. The mean score on the changed funding was 1.814577 nats. Its excess over the actual entropy was 0.011173 nats, the relative entropy to the reference. To first order the change in mean score equals the entropy change on this fixed support, by differentiating the normalized finite sum. The physical conversion from this dimensionless score to luminous stress or inertial energy requires another measurement. [Exact decoder and continuing-book test](entropy.py)
