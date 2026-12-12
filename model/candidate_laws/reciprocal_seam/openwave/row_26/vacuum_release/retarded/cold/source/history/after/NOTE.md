# Read the same drive with a three-owner history

**One additional local question makes the conditional history respond to the same signed work as the magnetic shell.** After the last field comparison, owner 1 reports whether it holds a lower. Keep both outcomes. Then read the [two parity signs and the alternating history](../NOTE.md). The charge question removes six interfering contributions. The remaining comparison involves a temporary departure from the 90 opening words. Projecting the drive onto those words would miss the signal.

The coefficient varies appreciably between the two finite waits. In the smooth large-range limit it is strictly positive, in a bounded interval that excludes three simple clock conversions. This is a test of a commissioned recorder. Its entropy has no demonstrated identification with that of a proper three-dimensional ball.

[Replay](drive.py) · [Simulated means and all seven paths](readings.json) · [Checks](test_drive.py) · [Independent magnetic measurement](../../NOTE.md)

## What the owners compare

Use matched copies of the [shield](../../../../clock_pair/shield/band/NOTE.md), its three colour-uniform modes and their mixtures. The three sector indices $0,1,2$ stand for $ac,ad,bd$ in that order. Let $\rho_{ij}$ be the real opening coefficients on those normalized sums. The [local kick](../../NOTE.md) measures $D=-2F\rho_{21}$ on these reflection-symmetric mixtures, with $F$ the single-hop visibility. In a transfer $\Delta$ of opening probability, measure the history and shell **per unit of the same source exposure rate** $\epsilon$. The target is $\Delta\partial_\epsilon$ at zero. The change of history with the drive turned off is a separate comparison.

Use all 37 opening contacts with the [magnetic schedule](../../../dual/NOTE.md), including the charged exchanges that change the isolated price. A contact at lag $n$ gets exposure $\epsilon w_B(n)$, where $w_B(n)$ is the smooth window at $(T-n)c/(2B)$, $c=1/\sqrt6$, $B=32$ and $T=334,392$. The records use the declared field comparisons and pairing. Only after that drive, park the field, compare the owners on edges $S=(0,1)$ and $T'=(1,8)$ and use the return rail for $4R$ further signs. Use either the original two-sign prefix or, on fresh copies, precede it by the single charge report. The latter is a sharp two-outcome projection with no finer pointer. We chose this control after examining the paths. No observer discards an outcome or monitors the drive in progress.

On this tree the two dressed swaps obey the permutation relations even after arbitrary departures. A sequence returning all charges to their initial sites has zero net write on each edge by charge conservation and the absence of cycles. Thus the trivial, sign and two-dimensional standard representations exhaust the possibilities, with arbitrary multiplicities. The [prefix](../NOTE.md#reading-which-sector-contributes) gives two even signs on the trivial representation, two odd on the sign representation and opposite signs on the standard representation. Its mixed-sign effect is

$$
 \Pi=(2I-ST'-T'S)/3.
$$

Only this sector produces subsequent uncertainty. In every copy of it the next sign repeats with probability $1/4$. Write $h=-\frac14\log\frac14-\frac34\log\frac34$ for binary entropy in nats and $w$ for the total probability of mixed signs. For either instrument the entropy of the next $4R$ signs conditional on the entire prefix is exactly $4Rh\,w$. Thus two signs suffice to predict the derivative at any radius. The extra charge report replaces $\Pi$ by $\sum_j P_j\Pi P_j$, where $P_j$ selects the two possible answers at site 1. This argument includes all field records left unread.

## The seven contributions

A drive insertion acts with the odd generator $(1-X)/2$ for each dressed swap $X$. The derivative of a final effect $O$ at lag $n$ is $2\operatorname{Im}\langle O(n)(1-X)/2\rangle$. Each of the two three-cycles in $\Pi$ therefore contributes $+1/3$ times an imaginary overlap. A zero-write drive has real overlap because every opening has the same price. For a nonzero write, enumerate each single swap from an opening word and each cycle from a second opening word landing on the same material word. There are 30 copies of each path below, cancelling the normalization of the two colour sums.

For a drive write $u$ on edge $e$ and final cycle writes $i,j$ on $S,T'$, let $k=u\,d_e$ and $\ell=i\,d_S+j\,d_{T'}$ be their transverse displacements. The overlap equals

$$
 \exp[-(\|k\|^2+\|\ell\|^2)/2+\ell^* e^{-in\theta} k-in\,\delta V].
$$

Here $\delta V$ is the change of longitudinal price in the [electrical calculation](../../../../clock_pair/shield/band/price.py). With $C=(2,3)$ set $d_n=d_S^*e^{-in\theta}d_S$, $c_n=d_S^*e^{-in\theta}d_C$, $F=e^{-8d_0}$. The two adjacent radii of the dual triangle give $d_S^*e^{-in\theta}d_{T'}=d_n/2$ by subtracting them and using rotational symmetry. The replay uses the transverse part of the [field pilot](../../../../release/mesh.py), adding $n/108$ times $1/3$ and $\sqrt3/\pi-1/2$ respectively to its two sine entries before taking the negative imaginary convention. These projector entries follow from $E_{10}=-1/6$ and $E_{11}=1/3-\sqrt3/\pi$.

Put $A_n=F^2e^{16d_n}$, $B_n=F^2e^{-16c_n}$, $\delta=2/81$, $\xi=(8/27)(\sqrt3/\pi-1/2)$ and $J_n=F^4e^{24d_n-in\delta}$. Multiply each row by its indicated coefficient and take one third of the imaginary part. Sum over the lag weights to get $\partial_\epsilon w$.

| Edge | Coefficient | Overlap | Lower answer agrees on both arms |
|---|---|---|---|
| $S$ | $\rho_{00}$ | $A_ne^{-in\xi}$ | No |
| $S$ | $\rho_{11}$ | $A_n$ | No |
| $S$ | $\rho_{22}$ | $A_n$ | No |
| $C$ | $\rho_{20}$ | $B_ne^{-in\xi}$ | No |
| $C$ | $\rho_{02}$ | $B_n$ | No |
| $T'$ | $\rho_{22}$ | $A_ne^{-in\delta}$ | No |
| $T'$ | $\rho_{21}$ | $J_n$ | Yes |

In the last row a lower moves from 1 to 8 in the drive. The comparison arm brings it from 0 to 8 via 1. Both alternatives answer that 1 has no lower at readout. All other charged contributions change that answer between the alternatives. Therefore the conditional history with the charge report satisfies

$$
 \Delta\partial_\epsilon S_R=R\,g_B\Delta D,\qquad
 g_B=-\frac{2h}{3F}\sum_{n=0}^T w_B(n)\operatorname{Im} J_n .
$$

This holds for all transfers between the three uniform modes. It is also their exact two-radius slope after division by $\Delta D$ when nonzero. The **complete** history adds a prefix derivative $(\log 2)\Delta\partial_\epsilon w$. At zero rate each charge answer gives the same prefix probabilities $(1/3,1/6,1/2,0)$. The charge probabilities have zero rate derivative because a diagonal address comparison can pair only equal-price openings with real single-hop overlap. The initial odd probability within either answer also has zero rate derivative because every opening changes the answer under $S$, and the sign sector starts at zero probability. Thus only the first two prefix probabilities exchange weight. Newly occupied outcomes of order $\epsilon^2$ contribute zero first entropy derivative. For radii $a,b$ this intercept adds its value divided by $a+b$ to the two-radius slope.

## Finite comparison

The entries are conditional entropy derivatives per pitch per unit drive, on the same contrasts as the [opening test](../NOTE.md#matched-openings-and-what-changes). Identical charge addresses in the first contrast mean identical probabilities on every opening word.

| Transfer | $\Delta D$ | Original 334 | Charge read 334 | Original 392 | Charge read 392 |
|---|---:|---:|---:|---:|---:|
| High minus matched addresses | 0.686765 | −54.875 | 1.802 | −23.384 | 8.481 |
| High minus low | 1.093914 | −43.928 | 2.871 | −19.530 | 13.510 |
| Equal work, endpoint mixture minus middle | 0.324264 | −49.691 | 0.851 | −20.732 | 4.005 |
| Equal kick, half high and half low minus middle | 0 | −36.670 | 0 | −14.943 | 0 |

The equal-kick transfer gives zero magnetic change. Without the extra report the history still responds. With the report, the gains are 2.62447 and 12.34980. The coarse and fine field extrapolations differ by less than $2\times10^{-6}$ in these gains. That comparison tests regulator sensitivity. The two waits are far from interchangeable. A single impulse at lag 1 gives positive 0.024576 for the first transfer on **both** instruments.

The [tests](test_drive.py) construct the two balanced exposures on every edge separately and sum their half differences at lags 1 and 9. This checks the derivative because an individual swap is an involution. The test uses a 12 by 12 transverse mode regulator and the same plane longitudinal prices on both sides. A separate 64 by 64 test compares Fourier modes and the field pilot with the finite projector correction. These are checks of predicted ensemble means, with no sampling or finite-rate tolerance claimed.

## Does the gain settle at large range?

Take the regular plane first and differentiate at zero rate before sending $B$ to infinity with $T/B$ fixed above $2/c$ up to integer rounding. This keeps a plateau of length proportional to $B$. There are two different limits.

**The charge report gives a finite positive gain.** The following bounds do not use the numerical visibility. On the Fourier torus with uniform measure set
$$
 \lambda=6-2\cos u-2\cos v-2\cos(u-v),\quad
 \Omega=\sqrt{\lambda(1-\lambda/36)},\quad
 \theta=2\arcsin(\sqrt\lambda/6).
$$
The integral for $d_n$ has weight $(2-2\cos u)/(36\lambda\Omega)$ times $e^{-in\theta}$. By averaging the three equivalent directions this weight becomes $1/(108\Omega)$. Write $d_n=\int e^{-in\theta}\nu(\theta)d\theta$ on $[0,\pi/3]$. The density is $\nu(\theta)=f_\lambda(\lambda(\theta))/18$ because $d\lambda/d\theta=6\Omega$, where $f_\lambda$ is the density of $\lambda$. Its mass $M=d_0$ is at most $M_*=\pi\sqrt2/(216\sqrt3)$ by $\Omega\ge\sqrt3\sqrt{u^2+v^2}/\pi$ and enclosing the square in its circumscribed disk.

A bound on the fourth Fourier powers handles all possible higher aliases. Fix $u$ and write $\lambda=6-2\cos u-b\cos y$ with $b=4\cos(u/2)$ and $y$ uniform on $[0,\pi]$ by symmetry. The conditional contribution to $\nu$ is $1/(18\pi b\sin y)$. Its $4/3$ power integrates against $d\theta=b\sin y\,dy/(6\Omega)$. Using $\Omega\ge\sqrt3|\sin(u/2)|$ then the triangle inequality for the averaged density gives
$$
 \|\nu\|_{4/3}\le
 A=\left(\frac{4^{-1/3}(3\pi/2)}{6\sqrt3(18\pi)^{4/3}}\right)^{3/4}\frac{16}3
 <0.03686.
$$
Indeed $\int_0^\pi\sin^{-1/3}y\,dy\le3\pi/2$, and the normalized integral of $\sin^{-3/4}t\cos^{-1/4}t$ on $[0,\pi/2]$ is at most $4+4/3$ by the linear lower bounds for sine and cosine and splitting the interval at its midpoint. Hausdorff–Young on the circle gives $\sum_n|d_n|^4\le2\pi A^4$. In $e^{24d_n}$ the summed remainder after degree three is therefore bounded in absolute value by
$$
 E=2\pi A^4\,24^4 e^{24 M_*}/24 <0.214.
$$
It converges under the bounded windows by absolute summability.

Each term of degree $j\le3$ in $e^{-in\delta}e^{24d_n}$ has frequency $x=\delta+\sum_{i=1}^j\theta_i$ between $\delta$ and $\delta+\pi$. At such a frequency the weighted sum of $e^{-inx}$ tends to $1/(1-e^{-ix})$. Indeed summation by parts gives the plateau endpoint plus a Fourier sum of the differences of the weights. Their total variation is $O(B^{-1})$, so the latter sum vanishes uniformly away from multiples of $2\pi$. The negative imaginary part tends to $\tfrac12\cot(x/2)$. Put $y_*=\tfrac12\cot(1/81)$ and $z=24M_*$. Only degree three can give a negative term, bounded below using $\cot((\delta+\pi)/2)=-\tan(1/81)$. Since $F^3=e^{-24M}$,
$$
 11.35 <
 \frac{2h}3 e^{-z}\left(y_*-\frac{z^3}{12}\tan(1/81)-E\right)
 \le g_\infty \le
 \frac{2h}3 (y_*+E)<15.27.
$$
The upper bound uses $e^{-24M}\sum_{j=0}^3(24M)^j/j!\le1$. The [replay](drive.py) evaluates both bounds.

**Without the charge report the per-pitch response can grow logarithmically.** The measure for $c_n$ has the additional factor $\cos v$ before angular averaging. Its absolute density is bounded by $\nu$. Near zero both densities equal $\nu_0+O(\theta^2)$, with $\nu_0=1/(72\pi\sqrt3)$ from the quadratic form $2(u^2-uv+v^2)$ at the unique minimum. Indeed in polar coordinates the radial substitution to $\lambda$ has its leading Jacobian from that quadratic form and a relative correction $O(\lambda)$ uniformly in angle. The higher remainder estimate applies unchanged. The terms with positive detuning have finite limits as above. At zero detuning degrees two and three have integrable inverse frequency by bounded density at zero, and the constant term is real. At degree one, subtract the density $\nu_0$ on $[0,\pi]$. The remainder divided by frequency is integrable, so its weighted response stays bounded by the geometric sum estimate. The subtracted part gives $-\nu_0\log B+O(1)$ in the imaginary sum by summing $-(1-(-1)^n)\nu_0/n$. Hence
$$
 \Delta\partial_\epsilon w_{\rm original}
 =-\frac{16 F^2\nu_0}{3}
 \Delta(\rho_{11}+\rho_{22}-\rho_{02})\log B+O(1).
$$
For half high and half low minus middle the bracket changes by $-1/2$ even though $\Delta D=0$. For high minus matched addresses it changes by $-2/(1+\sqrt{1+2F^2})$. The negative finite responses in the table do not determine that asymptotic sign.

## Calibration still to identify

The extra report now predicts the same $\Delta D$ as the magnetic survey in the same perturbation. If this specific entropy were the regional first law, the two-radius projection in [the exposure test](../../stress/NOTE.md) would require $g_\infty=\pi$ times the independent conversion of $\Delta D$ to mass per unit rate. Three proposed conversions give $\pi$ for one pitch per unit exposure, $\pi\sqrt6$ for one rate insertion per field comparison at speed $1/\sqrt6$, and $2\pi^2$ for the rail advancing one pitch per two exposures of $\pi$. None lies in the proved interval. These are conditional unit tests. An identification of proper volume, stress and boundary cost is still needed. The entropy comes from alternating measurements and its gain changes under a local change of reader. Matching that gain by choosing a clock after the comparison would supply the missing normalization.

From RER run

~~~sh
p=model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.cold.source.history.after
python3 -B -W error -m "$p.drive" --verify
python3 -B -W error -m pytest -q -p no:cacheprovider model/candidate_laws/reciprocal_seam/openwave/row_26/vacuum_release/retarded/cold/source/history/after
~~~
