# What can one clock and two oblique tracks reconstruct?

**2a and 2b · conditional spherical calibration.** A sends one light pulse and one free massive probe across a shell. Other observers report **bearings**. Only A times the returns. The readings give the clock rate and radius at each ring relative to A and the volume between rings. With the paths alone one speed is generically missing. Even the **sign** of a fixed-volume area change can depend on it.

Use this to test [the entropy change measured by 21 and 36](GRANT.md) on [a curved reference](SHAPE.md). The [radial radar experiment](../../experiments/cut_variance/nested_sources/annular_balance/shell_survey/radar_tracers/README.md) uses a centre timing a moving reflector. The [two-speed experiment](../../experiments/cut_variance/nested_sources/annular_balance/motion_and_light/TWO_SPEEDS.md) uses turns on each ring. Here the duration comparison takes place at the inner ring.

## Available comparisons

Assume a static spherical reconstruction on an annulus with light speed one,
$$d\mathcal S^2=-N^2 dT^2+ds^2+R^2d\Omega^2.$$
Here $s$ is proper radial distance, $N,R>0$ and $dR/ds>0$. The parameter $T$ represents stationarity. A is at the inner marker. Match the round shells on both paths. Observer 0 at the centre compares azimuths of stations by radial signals. Each station measures the angle $\theta$ of the track to the outward radial direction. Require direct outward equatorial paths with $0<\theta<\pi/2$, increasing azimuth and no radial turning. The light path L and massive path M can cross a ring at different azimuths. Require stationary receivers, negligible disturbance or repeatable tracks, calibrated angles and a check of spherical symmetry.

Along either path the radial and transverse parts of spatial length give
$$d\xi=ds/R=\cot\theta\,d\phi,\qquad \xi_A=0.$$
The two integrals must agree at independently matched rings.

## One number missing from the bearings

Let $r=R/R_A$, $n=N/N_A$ and
$$
 c=\frac{\sin\theta_{L,A}}{\sin\theta_L},\qquad
 j=\frac{\sin\theta_{M,A}}{\sin\theta_M}.
$$
Let $u$ be the squared launch speed of M at A. On each track the ratio of angular momentum to Killing energy, $(R/N)v\sin\theta$, is conserved, with local speed $v$. Light has $v=1$. For M the energy per unit mass $N/\sqrt{1-v^2}$ is constant. These are the first integrals of the [geodesic comparison](../../experiments/cut_variance/nested_sources/annular_balance/motion_and_light/TWO_SPEEDS.md#a-local-angle), equivalently the [fixed-energy Jacobi metric](https://arxiv.org/abs/1508.06755). Consequently
$$
 c=r/n,\quad j=cv/\sqrt u,\qquad
 j^2=c^2+\frac{1-u}{u}(c^2-r^2).
$$
Therefore
$$
 r^2=\frac{c^2-u j^2}{1-u},\qquad n=r/c .
$$
Require positive radius and lapse and the stated monotonicity. For a smooth profile $F=dR/ds=d\log r/d\xi$. The shell volume is $4\pi R_A^3\int r^3d\xi$. A stationary receiver B must measure a stable pilot from A at $1/n_B$ times its emitted rate in independently calibrated units. Hold out this comparison.

**A third track.** For a further massive launch H define $j_H$ in the same way. The difference $j_H^2-c^2$ must be a positive constant times $j^2-c^2$. Determine the factor at one intermediate reading where the denominator is resolved away from zero. Withhold the third bearing at the outer ring. A nonconstant ratio or an unmatched zero rejects the common description. If $j=c$ everywhere then $r=c$ and $n=1$ already, and every massive profile must agree with the light profile.

**Why this freedom is real.** For any $k>0$ replace
$$
 \tilde r^2=c^2+k(r^2-c^2),\quad \tilde n=\tilde r/c,\qquad
 \frac{1-\tilde u_i}{\tilde u_i}=\frac{1-u_i}{k}
$$
for every untimed massive launch from A. Keep $\xi$ and $R_A$ fixed. Wherever the new profiles remain admissible, use $d\tilde s=R_A\tilde r\,d\xi$. The optical geometry and all the $j_i$ are unchanged. The first integrals give the same angles and $d\phi/d\xi=\tan\theta$ gives the same paths. Conversely the inversion puts every such alternative in this family apart from ordinary choices of units, when some $j_i\ne c$. Launch speeds and energies are free in this comparison.

## How A fixes the speed without knowing the length

On each outward leg ending at a common outer radius, use the measured light profile on the rings visited by that path. Form
$$
 I_i=\frac{1}{\sin\theta_{i,A}}\int c^2\,d\phi_i,\qquad i=L,M .
$$
Reflect each path promptly with reversed velocity and the same local energy, or bound the handling delays independently. Write $T_i$ for half the corrected round trip at A. Stationarity makes the legs equal. Along the outward track
$$
 N_A\,dT=\frac{R_A c}{v\sin\theta_i}\,d\phi_i
 =\frac{R_A c^2}{v_{i,A}\sin\theta_{i,A}}\,d\phi_i.
$$
It follows that
$$
 \sqrt u=\frac{T_L I_M}{T_M I_L},\qquad R_A=T_L/I_L .
$$
The ratio uses one stable clock at A. A common clock gain cancels in $u$. Using $R_A$ as a length across preparations needs a transferable unit. The [band comparison](SHAPE.md) eliminates one unknown change of this gain. Relative drift between the two timings remains a source of error. A launch speed near one or an almost radial track can make the inversion poorly conditioned.

## Opposite area readings on identical untimed paths

Write $y=e^\xi\in[1,2]$ and perturb a flat reference by $\lambda$. Suppose the two observed functions satisfy
$$
 c^2=y^2(1+2\lambda(y-1)),\qquad
 j^2=y^2(1+4\lambda(y-1)).
$$
For sufficiently small $|\lambda|$ both $u=1/4$ and $u=3/4$ work, each held fixed across preparations. One obtains $\delta\log r=(y-1)(1-2u)/(1-u)$ at zero exposure, so $\delta(1-F)=-y(1-2u)/(1-u)$. A change of radial label cannot affect that variation at flat reference. The [area integral](RING.md) $\int_1^2 y^2\delta(1-F)\,dy$ is **$-5/2$ or $15/2$**. A third untimed path with twice the profile difference can accompany both. The return-time ratio separates these physically inequivalent accounts.

## A finite resolution check

For each radial cell take bounds on $\sin\theta$, $\cot\theta$ and $c$ throughout the cell, and on the azimuth increments of both tracks. Multiply the bounds on the integrands by those increments and add. Propagate positive intervals through the timing ratio and the radius and clock formulas. A sample at one point does not bound a cell without a regularity or interpolation control.

[Replay](oblique.py) uses a supplied annulus $1\le y\le2$, $R_A=1$, $r=y$, $n=2/(1+y)$, $ds/dR=1+y^2/4$. It generates bounds on time from the independent radial integrand $(ds/dR)/(n v\cos\theta)$ and on angles from the spatial track. The inverse receives only the angle enclosures and two timings. The massive launch speeds are $3/5$ and $4/5$, the three starting sines $1/2,2/5,3/5$. At 2,048 cells, outward rounding gives

| Reading | Recovered interval | Held value |
|---|---:|---:|
| First massive launch speed | 0.5983 to 0.6017 | 0.6 |
| Outer to inner areal radius | 1.9827 to 2.0172 | 2 |
| Outer to inner clock rate | 0.6609 to 0.6724 | 2/3 |
| Third track's last sine, using its middle comparison | 0.17457 to 0.17458 | 0.1745743… |

With 64 cells the rate interval includes 0.7 and with the finer cells it excludes 0.7. The third-bearing precision uses sharp endpoint data. Real detector errors and turnaround uncertainty must be included in the inputs. Run `python3 -IBS oblique.py` here. No such identified tracks or angular instruments have yet been established in the grant experiment.
