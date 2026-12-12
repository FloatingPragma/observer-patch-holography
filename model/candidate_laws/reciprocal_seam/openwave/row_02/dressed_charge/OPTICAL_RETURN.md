# Can the charged band pay for a field quantum?

A forced exchange from **5017 to 5019** deposits **$1/24$** of excess field energy in the restored hexagon. This equals the band edge of the tree guide. The receiver can distinguish the two readings. The excess changes with the delay before a second exchange, survives a complete return and is identical for a different load. Its mean occupation is **0.01863 quanta**. In the static simultaneous meter, no line of the lowest 66 can fund one free loop quantum from its own energy. [Detector](optical_return.py) · [Two-face and oscillator checks](test_optical_return.py)

## What is compared?

Use Level 4 of `20261203-electric-seams-v1`, seed 2026120113. The manifest SHA-256 is `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. The journal SHA-256 is `bcb6e3a640ca2d4214c754f6d02720a0b0754006203deb0b2831d1982c1e9593`. It supplies the enrollment and the [entrance at 2661 and 2663](ALTERNATING_SOURCE.md). Use replicas with [1318 to 1319 reopened](NEUTRAL_CLOCK.md#does-the-light-of-the-same-guide-give-this-speed). Name 5017, 5019 and 5016 respectively $A,B,C$. These are sites 32 through 34. Orient the loop through 1318, $A,B,C$, 1316 and 1319. The rest of the prepared tree keeps its original closures.

Start with the minimum longitudinal field for the entrance charges and the [c5 vacuum](../../../SPEC.md#declared-construction) about that mean. Retain both collar coins, placing the charged lower at 2663 by a swap if needed, waiting otherwise. Route this lower through neutral uppers to $A$. Every link through this loading is a bridge, so the charge writes take each minimum into the next and leave the loop vacuum intact. Park the supports. Observer $B$ counts the booked comparisons with $h=1/3$ per comparison. Use the electric action $\kappa=18$ with zero extra linear phase.

Exchange $A,B$ once. Either leave the lower at $B$, or after $k=1$ or 4 free steps exchange back to $A$ or onward to $C$. Keep other material exposures off. Compare the readings on the seam **$B$ toward $C$** after one, two or three free steps following the last write. Each duration uses fresh replicas. The opposite reading at $C$ has the reversed sign. Subtract the static reading from a matched copy with the same final charge order prepared at its longitudinal minimum. For the control, use the incoming vacancy and double without the strict service. Route the double from 2663 to $A$ through the uppers and leave the vacancy at 2661. This is a separate supplied preparation. It preserves the total material load and every signed charge. The landing owner measures load two in place of one. The field readers alone cannot tell the two trials apart.

## Why the first pulse costs exactly the band edge

Let $g$ be the oriented loop vector, $\|g\|^2=6$. The minimum longitudinal field subtracts $g(g^\mathsf T E)/6$ from the tree field extended by zero. A forward exchange on either tested seam writes $+3$ in thirds of $e$. Relative to the destination minimum the extra electric mean is $g/2$. Its excess in the conserved field quadratic is $W=6(1/2)^2/(2\kappa)=1/24$. The longitudinal cost of the first exchange is separately $1/72$, so the total increase in that meter is $1/18$. The external exchange controller supplies the work.

For a signed write $d$ on one edge of a single $m$-link cycle the same projection gives $W=d^2/(2\kappa m)$. A tree transfer across bare cut $F$, changing the field from $F-d$ to $F$, gives half the alternating work magnitude $|M|=|d(2F-d)|/(4\kappa)$. For $d\ne0$ these agree exactly when $m|2F-d|=2|d|$. Here $d=3$, $F=1$ or 2 and $m=6$. The equality survives a change of action scale. It also survives replacing the lower with the double. Any additional integer circulation before free evolution changes the first residual coefficient from $1/2$ to $1/2+l$, $l\in\mathbb Z$, whose square is at least $1/4$. The minimum concerns a single final charge transfer starting from the relaxed field. A preceding field pulse or a free step between writes changes the comparison.

## Two readings predict the third

The registered face areas 1 and 2559 give the one nonzero squared frequency $\lambda=6(1+1/2559)$. Write $a^2=h^2\lambda$ and $\cos\theta=1-a^2/2=5117/7677$. If $x$ is the excess along each oriented loop link, the two face updates reduce to $y'=y-h\lambda x$, $x'=x+hy'$. Here $y$ is the difference of the two oriented face fields in the seam update. Hence two successive excess means $x_1,x_2$ give

$$
Q=\frac{x_1x_2+(x_2-x_1)^2/a^2}{6},\qquad
x_3=(2-a^2)x_2-x_1 .
$$

Indeed $y_2=(x_2-x_1)/h$ in the conserved quadratic $(x_2^2+y_2^2/\lambda-hx_2 y_2)/6$. Free evolution rotates a displacement by $\theta$. The second write adds or subtracts the original displacement. Thus $Q_\pm(k)=2W(1\pm\cos k\theta)$ with plus for onward and minus for return. A reset of the field to the minimum before that write predicts $W$ in both trials.

| Material programme | Expected excess $Q$ | Simulated interval from two means |
|---|---:|---:|
| One exchange | 0.041667 | 0.04012 to 0.04444 |
| Return after 1 | 0.027789 | 0.02647 to 0.02898 |
| Onward after 1 | 0.138878 | 0.13554 to 0.14260 |
| Return after 4 | 0.164596 | 0.16090 to 0.16922 |
| Onward after 4 | 0.002070 | 0.00182 to 0.00235 |

The [vacuum covariance](PATH_CLOCK.md#full-field-calculation) gives one seam variance $\sigma^2=\kappa\lambda/(12\Omega)$ with $\Omega=\sin\theta/h$. The detector simulation draws each Gaussian sample mean from $N=2^{23}$ independent preparations, seed 50175016. The 15 signal-minus-reference means each have error below $b=2\sigma\sqrt{\log(30/0.005)/N}<0.004087$ simultaneously except with probability at most 0.005. For observed $x_1,x_2$ use energy radius $b(|x_1|+|x_2|+b+4(|x_1-x_2|+b)/a^2)/6$. All five held third means fall within $(4-a^2)b$ of their forecasts.

## Interference after the charge returns

On separate copies compare the return with a hold at $A$ using a coherent control on $A,B$. Read its two signs on matched real and imaginary settings. Both arms restore the same stocks. The first swap translates the oscillator by a real displacement $\alpha$ in the chosen phase convention, with $\alpha^2=W/\Omega$. The return translates by $-\alpha$. The hold-to-return overlap is

$$
Z_k=\exp[-ikh/72+\alpha^2(e^{-ik\theta}-1)],\qquad
|Z_k|=\exp[-Q_-(k)/(2\Omega)] .
$$

The phase includes the full longitudinal difference during the dwell. At $k=1$ it is exactly $-1/54$. The one-pulse field has coherent occupation probabilities $p_0=e^{-\alpha^2}=0.98154$ and $p_1=\alpha^2p_0=0.01829$. The stationary field cost and the retained circulation both enter the measurement.

Each sign has probability $(1+\operatorname{Re}Z_k)/2$ or $(1+\operatorname{Im}Z_k)/2$ of plus. With $N$ independent draws per setting, Hoeffding's inequality bounds both complex errors by $2\sqrt{\log(8/0.005)/N}<0.001876$ except with probability at most 0.005. The two measured visibilities 0.993859 and 0.963896 agree with the independent field intervals and exclude unit visibility. Combining the two error budgets gives at least 99% joint coverage for these simulated detectors under the supplied calibration.

## Can the charge transfer supply exactly the pulse?

Use the [charge-change preparation](NATIVE_ARM.md) with the extra bridge to 3737. Open the same loop. For a lower at $A$ and $B$ the tree sums are 238 and 235 and the circulations are $-3$ and zero. The longitudinal minima are $473/72$ and $470/72$. If the loop starts in its vacuum about the minimum at $A$, the longitudinal drop **pays exactly $1/24$** into the loop at the forced hop. The total change in the conserved quadratic is zero. In the return formula replace $1/72$ by $-1/24$. The phase at $k=1$ then vanishes while the visibility is unchanged. The rotation generator instead assigns a net change $(\nu/\Omega-1)/24=0.005353$. Matching the quadratic means does not establish zero work in every meter.

The relaxed loop is supplied. Keeping the loop open throughout the 303 loading steps gives another result. Replay every signed current on its oriented link, adding the loop component of each write to $x$ before each free step. Both sharp outcomes give the same displacement after one alignment booking to 2663 and 31 bridge hops to $A$. The loop holds 0.02567390 above vacuum. Adding $1/2$ to $x$ changes the total quadratic by $(x-hy/2)/6=0.06538495$. The [check](test_optical_return.py) sums the retained impulses independently by their phase turns.

## A bound for the static release

In the one-lower sector with all 65 path exchanges active, write $V_j$ for the longitudinal minimum with the lower at $j$. The signed tree circulations are $-5$ through site 32, $-2$ at 33 and $1$ thereafter. Subtracting the squared circulation over six from the corresponding 394 or 391 and dividing by 36 gives $\min V=2321/216$, $\max V=2363/216$. The span is $7/36$.

For the simultaneous generator $H=V+K+\nu N_{\rm loop}$ choose the positive rotation frequency $\nu=\theta/h=2.52373025$ and remove the common vacuum term. The conserved quadratic reads $\Omega N_{\rm loop}$ above vacuum with $\Omega=2.23641744$. These two conventions differ at finite step. For oscillator vectors $\psi_j$ in the local longitudinal frames and unitary link translations $W_j$, the exchange form is $J\sum_j\|\psi_j-W_j\psi_{j+1}\|^2/2$, between zero and $2J\|\psi\|^2$. The 66-dimensional vacuum subspace has Rayleigh quotients at most $\max V+2J$. Its orthogonal complement has quotients at least $\min V+\nu$. The min–max principle therefore gives a lower bound on the separation between levels 66 and 67, counting from one, of $\nu-2J-7/36$. At $0\le J\le1$ it exceeds 0.32928. Even using the quadratic energy in place of the rotation generator gives a separation above $1/24$, since $\Omega^2-(161/72)^2=5167751/3771925056>0$.

Every energy in that lowest spectral block lies below the cost of a free quantum plus the least possible remaining material energy. Thus an energy-conserving release from that block with no outside work cannot fund one on-shell quantum of this loop. This does not forbid oscillator dressing in a coupled eigenvector. The bound assumes the static coupling, these parked supports and this single mode. Sudden swaps supply work. Other apertures and the original camera have different energy budgets.

~~~sh
pkg=model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge
python -B -m "$pkg.optical_return"
python -B -m unittest "$pkg.test_optical_return"
~~~
